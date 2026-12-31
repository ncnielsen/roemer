#!/usr/bin/env python3
"""formula.py NUMBER OUT.json: one star. The leakage with three diffusion times, the references T1, T2, S (and T3, added after the plan), and what PLAN.md
reports without a criterion. NR_EOS_TABLE, NR_EOS_TABLE_2: LS220 and APR."""
import json, sys, time
import numpy as np
from scipy.optimize import minimize_scalar
from stars import C, HC, LU, MEV, STARS, b, profile, structure
from transport import Sphere

MANY = np.array([1, 1, 4.0])
UNIT = np.array([1.0, MEV])  # number 1/s, energy erg/s


def lengths(p, end="star"):
    """The way out from every node, cm."""
    past = p.beyond if end == "star" else np.interp(-10.0, -p.star.x, p.star.r) and -np.interp(np.interp(-10.0, -p.star.x, p.star.r), p.r[::-1], p.prop[::-1])
    return np.maximum(p.prop + past, 0) * LU


def times(p, tau=None, length=None):
    """The two forms of the diffusion time without their factor, [node, number or energy, species], in seconds."""
    tau = p.tau if tau is None else tau
    length = lengths(p)[:, None, None] if length is None else length
    return tau**2 / (C * p.k), length * tau / C


def volumes(p, cells=None):
    if cells is None:
        w = 0.5 * (np.concatenate(([0], np.diff(p.prop))) + np.concatenate((np.diff(p.prop), [0])))
        return 4 * np.pi * p.areal**2 * w * LU**3
    return 4 * np.pi * cells * (p.r**2 + cells**2 / 12) * p.psi2**3 * LU**3


def leak(p, t, cells=None):
    """[number, energy] x species at infinity for the diffusion time t."""
    eff = p.free / (1 + t * p.free / p.dens)
    a = p.al[:, None] ** np.array([1, 2])
    return np.einsum("i,ij,ijs->js", volumes(p, cells), a, eff) * MANY * UNIT[:, None]


VERSIONS = {"K6": (0, 6.0), "L3": (1, 3.0), "L6": (1, 6.0)}


def grey(p, kind, sp):
    """T1, T2 or T3 (added after the plan): N and L at infinity, the disagreement of moments and rays, iterations."""
    out, off, its, capped = np.zeros((2, 3)), 0.0, 0, 0.0
    for m in (0, 1):
        for s in range(3):
            pairs = p.free[:, m, s] / (C * p.dens[:, m, s])
            if kind == "T1":
                ka, k = pairs, np.maximum(p.k[:, m, s], pairs)
                capped = max(capped, float(np.mean(pairs > p.k[:, m, s])))
            else:
                ka = pairs if s == 2 else p.ka[:, m, s]
                k = ka + p.ks[:, m, s]
            j = (p.free[:, m, s] if kind == "T3" else ka * C * p.dens[:, m, s]) / (4 * np.pi) * p.al ** (3 + m)
            f, g, _, it = sp.solve(j[::-1], ka[::-1] * LU, (k - ka)[::-1] * LU)
            out[m, s] = 16 * np.pi**2 * f * LU**3 * MANY[s] * UNIT[m]
            off, its = max(off, abs(g / f - 1)), max(its, it)
    return out, off, its, capped


def spectral(p, groups, sp):
    """S: the occupation at each energy at infinity."""
    le = np.linspace(np.log(0.2), np.log(500.0), groups)
    out, rays, its = np.zeros((2, 3)), np.zeros((2, 3)), 0
    for e in np.exp(le):
        el = e / p.al
        for s in range(3):
            ka = p.pair[:, 1, s] / (C * p.dens[:, 1, s])
            if s < 2:
                ka = ka + p.abs2[:, s] * el**2 * b((1, -1)[s] * p.he - el / p.T)
            j = ka * b(el / p.T - p.h[:, s])
            f, g, _, it = sp.solve(j[::-1] * LU, ka[::-1] * LU, p.sca2[::-1] * el[::-1] ** 2 * LU, tol=1e-7)
            for m in (0, 1):
                w = 16 * np.pi**2 * LU**2 * C / HC**3 * e ** (3 + m) * (le[1] - le[0]) * MANY[s] * UNIT[m]
                out[m, s] += w * f
                rays[m, s] += w * g
            its = max(its, it)
    return out, float(np.max(abs(rays / out - 1))), its, 0.0


def axes(p):
    """Depth and length along the nearest axis; kappa from the integration along the radius. Averaged over directions."""
    r = p.r
    g = []
    for lo, hi in ((3**-0.5, 2**-0.5), (2**-0.5, 1.0)):
        u, w = np.polynomial.legendre.leggauss(8)
        m = 0.5 * (hi - lo) * u + 0.5 * (hi + lo)
        angle = 2 * np.pi - 8 * np.arccos(np.minimum(m / np.sqrt(1 - m * m), 1))
        g += list(zip(m, 6 * angle * 0.5 * (hi - lo) * w / (4 * np.pi)))
    keep = p.star.r > r[0]
    ro = np.concatenate(([r[0]], p.star.r[keep]))
    po = np.concatenate(([p.psi2[0]], (p.star.areal / p.star.r)[keep]))
    trap = lambda y, x: np.concatenate((np.zeros((1,) + y.shape[1:]), 0.5 * (y[1:] + y[:-1]) * np.diff(x).reshape((-1,) + (1,) * (y.ndim - 1)))).sum(0)
    out = {v: np.zeros((2, 3)) for v in VERSIONS}
    for m, w in g:
        tau, length = np.zeros_like(p.tau), np.zeros(len(r))
        for i in range(len(r)):
            b2 = r[i] ** 2 * (1 - m * m)
            q = p.psi2[:i + 1] * r[:i + 1] / np.sqrt(r[:i + 1] ** 2 - b2)
            tau[i] = -trap(q[:, None, None] * p.k[:i + 1], r[:i + 1]) * LU
            length[i] = (-trap(q, r[:i + 1]) + trap(po * ro / np.sqrt(ro**2 - b2), ro)) * LU
        t = times(p, tau, length[:, None, None])
        for v, (form, d) in VERSIONS.items():
            out[v] += w * leak(p, d * t[form])
    return out


distance = lambda a, ref, m=1: float(np.sqrt(np.mean(np.log(a[m] / ref[m]) ** 2)))


def main():
    name = list(STARS)[int(sys.argv[1]) - 1]
    clock, res = time.time(), {"star": name}
    s = structure(name)
    pro = {e: profile(name, e, s) for e in (0.04, 0.02, 0.01)}
    sph = {e: Sphere(p.prop[-1] - p.prop[::-1], (p.areal / p.al)[::-1]) for e, p in pro.items()}
    res["nodes"] = {str(e): len(p.r) for e, p in pro.items()}
    res["depth_centre"] = pro[0.01].tau[-1].tolist()
    for e in (0.02, 0.01):
        t = times(pro[e])
        res[f"leak_{e}"] = {v: leak(pro[e], d * t[f]).tolist() for v, (f, d) in VERSIONS.items()}
        for kind in ("T1", "T2", "T3"):
            o = grey(pro[e], kind, sph[e])
            res[f"{kind}_{e}"] = {"NL": o[0].tolist(), "rays": o[1], "iterations": o[2], "capped": o[3]}
    json.dump(res, open(sys.argv[2], "w"), indent=1)
    p = pro[0.01]
    t = times(p)
    # K6's luminosity on the matter's own clock (one lapse less), to compare with the earlier study and Roemer
    q = p.free / (1 + 6 * t[0] * p.free / p.dens)
    res["K6_local"] = (np.einsum("i,i,ijs->js", volumes(p), p.al, q) * MANY * UNIT[:, None]).tolist()
    short = lengths(p, "1e10")[:, None, None] * p.tau / C
    res["end_1e10"] = {v: leak(p, d * short).tolist() for v, d in (("L3", 3.0), ("L6", 6.0))}
    # where the light comes from, and the lengths there: averages with the weight of T1's own net emission are not used, K6's are
    w = volumes(p)[:, None] * p.al[:, None] ** 2 * q[:, 1]
    mean = lambda f: (np.sum(w * f, 0) / np.sum(w, 0)).tolist()
    res["layer"] = {"log10 rho": mean(p.x[:, None]), "T": mean(p.T[:, None]), "depth": mean(p.tau[:, 1]),
                    "tau/kappa": mean(p.tau[:, 1] / p.k[:, 1] / LU), "length": mean(lengths(p)[:, None] / LU)}
    ax = axes(pro[0.04])
    res["axes"] = {v: a.tolist() for v, a in ax.items()}
    res["cells"] = {}
    for h in (0.3, 0.15, 0.075):
        acc = {v: np.zeros((2, 3)) for v in VERSIONS}
        for m in range(16):
            hh = h * (1 + (m - 7.5) / 16 * h / s.hot_edge)
            c = profile(name, None, s, cells=hh)
            tc = times(c)
            for v, (f, d) in VERSIONS.items():
                acc[v] += leak(c, d * tc[f], hh) / 16
        res["cells"][str(h)] = {v: a.tolist() for v, a in acc.items()}
    json.dump(res, open(sys.argv[2], "w"), indent=1)
    for e, groups in ((0.04, 40), (0.02, 80)):
        o = spectral(pro[e], groups, sph[e])
        res[f"S_{e}"] = {"NL": o[0].tolist(), "rays": o[1], "iterations": o[2]}
    res["best"] = {}
    for ref in ("T1_0.01", "T2_0.01", "S_0.02", "T3_0.01"):
        a = np.array(res[ref]["NL"])
        for f, n in ((0, "K"), (1, "L")):
            m = minimize_scalar(lambda u: distance(leak(p, np.exp(u) * t[f]), a), bounds=(np.log(0.01), np.log(1000)), method="bounded", options={"xatol": 1e-4})
            res["best"][f"{ref[:2].strip('_')} {n}"] = [float(np.exp(m.x)), float(m.fun)]
    res["seconds"] = time.time() - clock
    json.dump(res, open(sys.argv[2], "w"), indent=1)
    print(name, f"{res['seconds']:.0f} s")


if __name__ == "__main__":
    main()
