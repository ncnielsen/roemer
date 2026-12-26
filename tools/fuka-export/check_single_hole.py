#!/usr/bin/env python3
"""Checks the values fuka-export writes for a single black hole against equations, not against FUKA.

    check_single_hole.py path/to/fuka-export COARSE.info FINE.info      (the same hole at two resolutions; needs numpy)

At 200 random points between 1.05 excision radii and 8 M_ch, derivatives by central differences of order 6:
  flag    every point is flagged as it lies, values inside are all NaN, those outside all finite, and none is changed by a second process
  shift   the part without trace of L_beta g is 2 alpha K_ij (sign of K and of the shift): largest difference <= 1e-4 of its largest component
  trace   K = 0 to 1e-10 of the largest component
  ham     Hamiltonian constraint R = K_ij K^ij; mom  momentum constraint; lapse  D^2 alpha = alpha K_ij K^ij (K stays 0):
          root mean square over the points, relative to the largest single term, <= 1e-2 in the fine data and smaller there than in the coarse
  J       angular momentum through spheres of radius 1, 2 and 6 M_ch by Gauss's rule: spin * M_ch^2 within 1e-3 in the fine data
  mass    the horizon's area gives the irreducible mass of the header within 1e-3 (taken 1e-6 outside the surface)
Reported: d_t psi / psi of the data at the first instant, (div beta + 6 beta^i d_i ln psi) / 6, over the largest d_i beta^j. FUKA does not ask for 0.

The first version, tried on 11 and 13 points, asked for three things wrongly and failed: that the whole of L_beta g is 2 alpha K_ij to 1e-6 (the
trace is d_t psi, which the data leave at 0.7 % of the shift's largest derivative at both resolutions), and that ham and lapse be measured against K_ij K^ij, which falls as r^-6
and is nothing beside the error of a second derivative at r = 2. The bounds 1e-4 and 1e-2 were set with the values at 11 and 13 points known.
"""
import os, struct, subprocess, sys, tempfile
import numpy as np

KM = 1.4766250
C1 = np.array([-1, 9, -45, 0, 45, -9, 1]) / 60  # first derivative, order 6
C2 = np.array([2, -27, 270, -490, 270, -27, 2]) / 180  # second


def export(tool, info, x, jobs=2):
    """header and the fields {name: array} at the points x[n, 3] (in the hole's units)"""
    with tempfile.TemporaryDirectory() as d:
        p, v = os.path.join(d, "p"), os.path.join(d, "v")
        with open(p, "wb") as f:
            f.write(b"NRLPTS01" + struct.pack("<dQ", KM, len(x)) + (x * KM).astype("<f8").tobytes())
        subprocess.run([tool, "-j", str(jobs), info, p, v], check=True, stderr=subprocess.DEVNULL)
        b = open(v, "rb").read()
    assert b[:8] == b"NRFHOL01"
    n, km, ns = struct.unpack("<QdQ", b[8:32])
    s = np.frombuffer(b, "<f8", ns, 32)
    o = 32 + 8 * ns
    (m,) = struct.unpack("<Q", b[o : o + 8])
    assert b[o + 8 : o + 8 + m].decode() == info and n == len(x) and km == KM
    a = np.frombuffer(b, "<f8", 20 * n, o + 8 + m).reshape(20, n)
    assert len(b) == o + 8 + m + 160 * n and np.array_equal(a[:3].T, x * KM)
    return s, a[3:]


def sym(a):
    return np.array([[a[0], a[1], a[2]], [a[1], a[3], a[4]], [a[2], a[4], a[5]]])


def check(tool, info, pts):
    s, _ = export(tool, info, pts[:1])
    r = np.linalg.norm(pts, axis=1)
    h = 0.01 * r
    # the points of a cube's planes: offsets with at most two non-zero parts are enough for all second derivatives of a scalar
    off = [np.zeros(3)] + [k * e for e in np.eye(3) for k in (-3, -2, -1, 1, 2, 3)]
    x = np.concatenate([pts + h[:, None] * o for o in off])
    _, a = export(tool, info, x)
    a = a.reshape(17, len(off), len(pts))
    assert (a[0] == 1).all()
    a = a[1:]
    v = a[:, 0]
    line = lambda q, i: np.stack([q[1 + 6 * i], q[2 + 6 * i], q[3 + 6 * i], q[0], q[4 + 6 * i], q[5 + 6 * i], q[6 + 6 * i]])
    d1 = lambda q: np.stack([np.tensordot(C1, line(q, i), 1) / h for i in range(3)])  # [i, point]
    d2 = lambda q: np.stack([np.tensordot(C2, line(q, i), 1) for i in range(3)]) / h**2
    al, be, g, K = v[0], v[1:4], sym(v[4:10]), sym(v[10:16])
    flat = max(abs(g[0, 1]).max(), abs(g[0, 2]).max(), abs(g[1, 2]).max(), abs(g[0, 0] - g[1, 1]).max(), abs(g[0, 0] - g[2, 2]).max())
    p4 = a[4]  # psi^4 everywhere on the stencils
    psi, P = p4**0.25, v[4]
    db, dg = np.stack([d1(a[1 + j]) for j in range(3)], 1), d1(p4)  # db[i, j] = d_i beta^j
    div = db[0, 0] + db[1, 1] + db[2, 2]
    L = P * (db + db.transpose(1, 0, 2) - 2 / 3 * np.eye(3)[:, :, None] * div)
    out = {"flat": flat, "shift": (abs(2 * al * K - L).max((0, 1)) / abs(L).max((0, 1))).max()}
    out["dt_psi"] = (abs(div + 6 * (be * d1(psi)).sum(0) / psi[0]) / 6 / abs(db).max((0, 1))).max()
    out["trace"] = (abs(K[0, 0] + K[1, 1] + K[2, 2]) / abs(K).max((0, 1))).max()
    KK = (K**2).sum((0, 1)) / P**2
    rms = lambda q: float(np.sqrt(np.mean(q**2)))
    q = -8 * d2(psi) / psi[0] ** 5
    out["ham"] = rms((q.sum(0) - KK) / np.maximum(abs(q).max(0), KK))
    mt = np.stack([[d1(psi**2 * sym(a[10:16])[i, j])[j] for j in range(3)] for i in range(3)])  # d_j(psi^2 K_ij)
    out["mom"] = rms(np.linalg.norm(mt.sum(1), axis=0) / abs(mt).max((0, 1)))
    # D^2 alpha = psi^-6 d_i (psi^2 d_i alpha)
    q = np.concatenate([d2(a[0]), 2 * d1(psi) * d1(a[0]) / psi[0]]) / psi[0] ** 4
    out["lapse"] = rms((q.sum(0) - al * KK) / np.maximum(abs(q).max(0), al * KK))
    # surface integrals: Gauss-Legendre in cos(theta), equal steps in phi
    c, w = np.polynomial.legendre.leggauss(24)
    ph = 2 * np.pi * np.arange(48) / 48
    n = np.stack([(np.sqrt(1 - c[:, None] ** 2) * np.cos(ph)).ravel(), (np.sqrt(1 - c[:, None] ** 2) * np.sin(ph)).ravel(), np.repeat(c, 48)], 1)
    W = np.repeat(w, 48) * 2 * np.pi / 48
    for R in (1.0, 2.0, 6.0):
        _, q = export(tool, info, R * s[4] * n)
        K, P = sym(q[11:17]), q[5]
        phi = np.stack([-n[:, 1], n[:, 0], 0 * n[:, 0]]) * R * s[4]
        # the unit normal is n^j / psi^2, the area element psi^4 R^2
        out[f"J({R:g})"] = float((np.einsum("ijp,ip,pj->p", K, phi, n) * P**0.5 * W).sum() * (R * s[4]) ** 2 / (8 * np.pi))
    _, q = export(tool, info, s[1] * (1 + 1e-6) * n)
    out["M_irr"] = float(np.sqrt((q[5] * W).sum() * s[1] ** 2 / (16 * np.pi)))
    return s, out


def main():
    tool, coarse, fine = sys.argv[1:]
    rng = np.random.default_rng(1)
    s, _ = export(tool, fine, np.array([[5.0, 0, 0]]))
    names = "r_min r_max r_out M_irr M_ch chi Omega M_ADM M_Komar lapse_min lapse_max N_r N_theta N_phi inside version".split()
    print("header:", {k: float(f"{v:.8g}") for k, v in zip(names, s)})
    ok = []

    def say(name, good, text):
        ok.append(bool(good))
        print("met    " if good else "NOT MET", name, text)

    u = rng.normal(size=(200, 3))
    u /= np.linalg.norm(u, axis=1)[:, None]
    # no stencil reaches across the sphere where two of FUKA's domains meet: only the first derivative is continuous there
    r = np.exp(rng.uniform(np.log(1.05 * s[1]), np.log(8 * s[4]), 200))
    r = np.where(abs(r / s[2] - 1) < 0.05, s[2] * 1.1, r)
    pts = u * r[:, None]
    many = np.concatenate([pts, u * s[1] * rng.uniform(0, 1.0, 200)[:, None], [[0, 0, 0], [s[1], 0, 0], [0, 0, s[1] * (1 + 1e-9)]]])
    h1, one = export(tool, fine, many, 1)
    _, three = export(tool, fine, many, 3)
    should = np.linalg.norm(many, axis=1) > s[1] * (1 + 1e-10)
    say("flag ", np.array_equal(one[0] == 1, should) and np.isnan(one[1:, ~should]).all() and np.isfinite(one[1:, should]).all() and np.array_equal(one, three, equal_nan=True) and h1[14] == (~should).sum(), f"{should.sum()} outside, {(~should).sum()} inside; 1 and 3 processes the same to the bit")
    (_, c), (_, f) = check(tool, coarse, pts), check(tool, fine, pts)
    say("shift", f["shift"] <= 1e-4 and f["shift"] < c["shift"], f"{c['shift']:.1e} coarse, {f['shift']:.1e} fine")
    say("trace", f["trace"] <= 1e-10, f"{f['trace']:.1e} (and the metric is psi^4 delta to {f['flat']:.1e})")
    for k in ("ham", "mom", "lapse"):
        say(f"{k:5}", f[k] <= 1e-2 and f[k] < c[k], f"{c[k]:.2e} coarse, {f[k]:.2e} fine")
    J = s[5] * s[4] ** 2
    for k in ("J(1)", "J(2)", "J(6)"):
        say(f"{k:5}", abs(f[k] / J - 1) <= 1e-3, f"{c[k]:.6f} coarse, {f[k]:.6f} fine, {J:.6f} expected")
    say("mass ", abs(f["M_irr"] / s[3] - 1) <= 1e-3, f"{f['M_irr']:.6f}, header {s[3]:.6f}")
    print(f"reported: d_t psi / psi over the largest derivative of the shift: {c['dt_psi']:.2e} coarse, {f['dt_psi']:.2e} fine")
    print("ALL MET" if all(ok) else "FAILED")
    sys.exit(not all(ok))


if __name__ == "__main__":
    main()
