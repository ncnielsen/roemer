"""The shape of the metric error on the shell from the dumps of examples/shells_gh_dump.rs (needs numpy).
python3 tools/shell_s3_mode.py <dump dir> <n:t> [n:t ...]
1 RMS (as judged) and its split into the axisymmetric part and the rest: the components are turned into the cylindrical frame (t, rho, phi, z), averaged over
  phi (4-fold symmetry of the grid: points of equal |z| and rho), and the rest is what is left.
2 the signed axisymmetric error at fixed places (radius, polar angle), so that grids can be compared at the same points.
3 mirror-even and mirror-odd parts under z -> -z."""
import sys
import numpy as np

PAIRS = [(0, 0), (0, 1), (0, 2), (0, 3), (1, 1), (1, 2), (1, 3), (2, 2), (2, 3), (3, 3)]
NAMES = ["tt", "tr", "tf", "tz", "rr", "rf", "rz", "ff", "fz", "zz"]
out = {}
for a in sys.argv[2:]:
    n, t = a.split(":")
    d = np.fromfile(f"{sys.argv[1]}/dump_n{n}_t{t}.bin").reshape(-1, 14)
    x, w, e = d[:, :3], d[:, 3], d[:, 4:]
    r = np.linalg.norm(x, axis=1)
    rho = np.hypot(x[:, 0], x[:, 1])
    g = np.zeros((len(d), 4, 4))
    for k, (i, j) in enumerate(PAIRS):
        g[:, i, j] = g[:, j, i] = e[:, k]
    L = np.zeros((len(d), 4, 4))
    L[:, 0, 0] = L[:, 3, 3] = 1
    L[:, 1, 1], L[:, 1, 2], L[:, 2, 1], L[:, 2, 2] = x[:, 0] / rho, x[:, 1] / rho, -x[:, 1] / rho, x[:, 0] / rho
    c = np.einsum("nai,nij,nbj->nab", L, g, L)
    f = np.stack([c[:, i, j] for i, j in PAIRS], axis=1)
    norm = np.array([1, 1, 1, 1, 1, 1, 1, 1, 1, 1.0])
    # smooth fit in cos(theta), degree 8, per radius and component = the axisymmetric part
    ct = x[:, 2] / r
    ir = np.rint((r - 1.3) * int(n)).astype(int)
    ax = np.zeros_like(f)
    co = {}
    s = np.sqrt(np.clip(1 - ct ** 2, 0, 1))
    odd = [1, 2, 6, 8]  # one rho or phi index: factor sin(theta)
    for i in range(ir.max() + 1):
        m = ir == i
        V = np.polynomial.legendre.legvander(ct[m], 8)
        for k in range(10):
            B = V * s[m][:, None] if k in odd else V
            q = np.linalg.lstsq(B, f[m, k], rcond=None)[0]
            ax[m, k] = B @ q
            co[i, k] = q
    W = w.sum()
    rms = lambda v: np.sqrt((w[:, None] * v ** 2).sum() / W)
    out[a] = co
    print(f"\nM/{n} at {t}M: RMS cartesian {rms(e):.3e}; axisymmetric part {rms(ax):.3e}, rest {rms(f - ax):.3e}; largest error at R = {r[np.abs(e).max(1).argmax()]:.3f}, cos = {ct[np.abs(e).max(1).argmax()]:.2f}")
    print("  by component, axisymmetric: " + ", ".join(f"{nm} {np.sqrt((w * ax[:, k] ** 2).sum() / W):.1e}" for k, nm in enumerate(NAMES)))
    print("  by component, rest:         " + ", ".join(f"{nm} {np.sqrt((w * (f - ax)[:, k] ** 2).sum() / W):.1e}" for k, nm in enumerate(NAMES)))
    for R in (1.3, 1.55, 1.8, 2.05, 2.3):
        i = round((R - 1.3) * int(n))
        print(f"  R = {R}: signed Legendre coefficients 0, 1, 2 (e-6): " + "; ".join(f"{NAMES[k]} " + " ".join(f"{co[i, k][l] * 1e6:+.1f}" for l in (0, 1, 2)) for k in range(10)))
