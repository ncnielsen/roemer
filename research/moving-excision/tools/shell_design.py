"""Design numbers for the comoving spherical shells (docs/plan_shells.md): python3 tools/shell_design.py

1. The outflow margin of a coordinate sphere (smallest speed, over the sphere, at which the slowest signal crosses it
   inwards), for a hole at rest, for a Galilean shift of the slices with a shell that tracks the hole (the model
   problem) or lags behind it, and for a Lorentz-boosted hole with a round or a contracted sphere.
2. The time step: max over points of sum_a |lambda_a| / spacing_a on the shell's patches against the Cartesian grid.
3. Points of a shell against a Cartesian box, and the cost relative to the box alone.
Equiangular cubed-sphere patches: on the +z patch n = (tan xi, tan eta, 1)/norm, xi, eta in [-pi/4, pi/4].
"""
import numpy as np

from ks import r_plus, single_hole_adm

O = (0.0, 0.0, 0.0)


def sphere_dirs(n=40):
    th = (np.arange(n) + 0.5) * np.pi / n
    ph = (np.arange(2 * n) + 0.5) * np.pi / n
    th, ph = np.meshgrid(th, ph, indexing="ij")
    return np.sin(th) * np.cos(ph), np.sin(th) * np.sin(ph), np.cos(th)


def margin(R, a, v_hole=0.0, v_surface=0.0, contracted=False, M=1.0, galilean=False):
    """min over the surface of (beta.n - alpha sqrt(gamma^nn) + v_s.n)/|n|: inward coordinate speed of the outermost
    light ray relative to the surface; n the outward gradient. Positive: every signal leaves the grid."""
    nx, ny, nz = sphere_dirs()
    g = 1.0 / np.sqrt(1 - v_hole**2) if contracted else 1.0
    x, y, z = R * nx / g, R * ny, R * nz
    cx, cy, cz = nx * g, ny, nz  # gradient of the surface function
    s = np.sqrt(cx**2 + cy**2 + cz**2)
    c = np.stack([cx / s, cy / s, cz / s])
    al, be, gu, _ = single_hole_adm(x, y, z, M, a, (0.0 if galilean else v_hole, 0, 0), O)
    if galilean:
        be = be.copy()
        be[0] -= v_hole
    bn = np.einsum("i...,i...->...", be, c)
    gn = np.sqrt(np.einsum("ij...,i...,j...->...", gu, c, c))
    return float(np.min(bn + v_surface * c[0] - al * gn))


def patch_sum(R, a, dr, dang, M=1.0):
    """max over the six patches at radius R of sum_a |lambda_a| / spacing_a (rho, xi, eta)."""
    t = np.linspace(-np.pi / 4, np.pi / 4, 41)
    X, Y = np.meshgrid(np.tan(t), np.tan(t), indexing="ij")
    D = np.sqrt(1 + X**2 + Y**2)
    worst = 0.0
    for ax in range(3):
        for sg in (1, -1):
            n = [None] * 3
            b, c = (ax + 1) % 3, (ax + 2) % 3
            n[ax], n[b], n[c] = sg / D, sg * X / D, sg * Y / D
            n = np.stack(n)
            e = np.eye(3)
            sh = lambda k: e[k][:, None, None]
            # xi = atan(x_b/x_a): grad = (x_a e_b - x_b e_a)/(x_a^2 + x_b^2)
            gx = (n[ax] * sh(b) - n[b] * sh(ax)) / (n[ax] ** 2 + n[b] ** 2) / R
            gy = (n[ax] * sh(c) - n[c] * sh(ax)) / (n[ax] ** 2 + n[c] ** 2) / R
            al, be, gu, _ = single_hole_adm(R * n[0], R * n[1], R * n[2], M, a, (0, 0, 0), O)
            tot = 0
            for grad, d in ((n, dr), (gx, dang), (gy, dang)):
                sp = np.abs(np.einsum("i...,i...->...", be, grad)) + al * np.sqrt(np.einsum("ij...,i...,j...->...", gu, grad, grad))
                tot = tot + sp / d
            worst = max(worst, float(np.max(tot)))
    return worst


def cart_sum(R, a, h, v=0.0):
    nx, ny, nz = sphere_dirs()
    al, be, gu, _ = single_hole_adm(R * nx, R * ny, R * nz, 1.0, a, (0, 0, 0), O)
    return float(np.max(sum(np.abs(be[k] - (v if k == 0 else 0)) + al * np.sqrt(gu[k, k]) for k in range(3)))) / h


if __name__ == "__main__":
    Rs = [0.6, 0.8, 0.9, 1.0, 1.1, 1.2, 1.3, 1.4, 1.5, 1.6, 1.7, 1.8, 1.9, 2.2]
    print("## 1. Outflow margin of the sphere R (units of c; positive = every signal leaves)")
    print("| R/M | " + " | ".join(f"{r}" for r in Rs) + " |\n|" + "---|" * (len(Rs) + 1))
    row = lambda name, f: print(f"| {name} | " + " | ".join(f"{f(r):+.3f}" for r in Rs) + " |")
    for a in (0.0, 0.5, 0.7, 0.9):
        row(f"at rest, a = {a}", lambda r: margin(r, a))
    for v in (0.3, 0.5):
        row(f"shifted slices v = {v}, tracking shell, a = 0.7", lambda r: margin(r, 0.7, v, v, galilean=True))
        row(f"shifted slices v = {v}, shell standing still, a = 0.7", lambda r: margin(r, 0.7, v, 0.0, galilean=True))
        for a in (0.0, 0.7):
            row(f"boosted v = {v}, round sphere, a = {a}", lambda r: margin(r, a, v, v))
            row(f"boosted v = {v}, contracted sphere, a = {a}", lambda r: margin(r, a, v, v, contracted=True))
    print(f"r+ (a = 0.7) = {r_plus(1, 0.7):.4f}")
    print("\n## 2. sum_a |lambda_a|/spacing_a times h (Cartesian spacing); dt/h * this <= limit")
    h = 1 / 16
    print("Cartesian, v = 0.3, at R = 1.3, 1.9, 2.0:", [round(h * cart_sum(R, 0.7, h, 0.3), 2) for R in (1.3, 1.9, 2.0)])
    print("| R_in | cells per 90 deg | angular spacing at R_in / h | sum | ratio to Cartesian at 1.9 |\n|---|---|---|---|---|")
    base = h * cart_sum(1.9, 0.7, h, 0.3)
    for R in (1.1, 1.2, 1.3, 1.4, 1.5):
        for n in (16, 24, 32, 40):
            d = np.pi / 2 / n
            s = h * max(patch_sum(r, 0.7, h, d) for r in (R, R + 0.2, R + 0.6, 2.6))
            print(f"| {R} | {n} | {R * d / h:.2f} | {s:.2f} | {s / base:.2f} |")
    print("\n## 3. Points (h = M/16, shell 1.3..2.6, radial spacing h)")
    nr = int(round(1.3 / h)) + 1
    for n in (24, 32):
        p = 6 * n * n * nr
        g = 6 * ((n + 6) ** 2 * (nr + 6)) - p
        print(f"{n} cells per 90 deg: {p} evolved, {g} ghosts; a box of 97^3 has {97**3}")
