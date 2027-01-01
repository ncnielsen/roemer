"""One radial line for ../SCALAR_LISTS.md: sizes_radial.py > ../results/spin06/sizes_radial.txt     (numpy, scipy; seconds)
The settled state of the scalar around a hole without spin, as a linear system on equally spaced radii, with the formulas of Roemer's list: fourth-order centred differences, shift term, dissipation, copied rates next to the cut-out.
It is a size, NOT the third calculation of the plan: written by the reader of both programs, in one dimension, without the grid's corners, boxes or rotation. All distances to the horizon can be chosen as at spin 0.6.
Settled: d_t phi = p + D phi = 0 and d_t p = 0. A copied point has had its source's rates since the start from zero, so it has its source's values."""
import numpy as np
from scipy.sparse import csc_matrix
from scipy.sparse.linalg import spsolve

D1 = {-2: 1 / 12, -1: -8 / 12, 1: 8 / 12, 2: -1 / 12}; D2 = {-2: -1 / 12, -1: 16 / 12, 0: -30 / 12, 1: 16 / 12, 2: -1 / 12}; D6 = {-3: 1, -2: -6, -1: 15, 0: -20, 1: 15, 2: -6, 3: 1}


def settled(h, offset, zone, cut, diss=0.5, shift=True, R=30.0, rh=2.0, bare=False):
    """the relative error of phi at the horizon r = 2 (4-point interpolation); offset: the first point's place between two grid points, 0 to 1"""
    r = (np.ceil(cut / h - offset) + offset + np.arange(int((R - cut) / h))) * h; n = len(r); N = 2 * n; b = np.zeros(N)       # unknowns phi_i, p_i
    s = np.clip((r - zone[0]) / (zone[1] - zone[0]), 0, 1); W = 1 if bare else s**3 * (10 - 15 * s + 6 * s * s); H2 = 2 / r; be = H2 / (1 + H2)
    i = np.arange(3, n - 3); rows, cols, vals = [], [], []
    def put(row, col, v): rows.append(row); cols.append(col); vals.append(np.broadcast_to(v, np.shape(row)))
    c = np.arange(3); e = np.arange(n - 3, n); one = np.ones(3)
    for q in (0, n): put(q + c, q + c, one); put(q + c, q + 0 * c + 3, -one); put(q + e, q + e, one)                    # copied points; the far end holds the exact field
    b[e] = exact(r[e]); g, be, ri = 1 + H2[i], be[i], r[i]; put(i, n + i, 1.0); put(n + i, n + i, 2 / ri**2)
    for o, w in D6.items(): put(i, i + o, diss / (64 * h) * w); put(n + i, n + i + o, g * diss / (64 * h) * w); put(n + i, i + o, g * be**2 * w / (12 * h * h) * shift)
    for o, w in D2.items(): put(n + i, i + o, (2 - g) * w / h**2)
    for o, w in D1.items(): put(n + i, i + o, (2 / ri - 2 / ri**2) * w / h); put(n + i, n + i + o, 2 * H2[i] * w / h)
    b[n + i] = -48 / ri**6 * (1 if bare else W[i]); A = csc_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), (N, N))
    x = spsolve(A, b); k = int(np.floor((rh - r[0]) / h)); t = (rh - r[k]) / h; L = (-t * (t - 1) * (t - 2) / 6, (t + 1) * (t - 1) * (t - 2) / 2, -(t + 1) * t * (t - 2) / 2, (t + 1) * t * (t - 1) / 6)
    return 100 * (sum(l * x[k - 1 + j] for j, l in enumerate(L)) / exact(rh) - 1)


def exact(r): return 2 / r * (1 + 1 / r + 4 / 3 / r**2)


def evolved(h, offset, zone, cut, diss=0.5, T=60.0, R=60.0, rh=2.0):
    """the same line evolved in time (RK4, step h/4) from phi = 0: a check of settled(); errors in % every 10M. The far end stands still: nothing comes back from it before about 2R"""
    r = (np.ceil(cut / h - offset) + offset + np.arange(int((R - cut) / h))) * h; n = len(r); s = np.clip((r - zone[0]) / (zone[1] - zone[0]), 0, 1); W = s**3 * (10 - 15 * s + 6 * s * s); i = np.arange(3, n - 3); H2 = 2 / r[i]; g = 1 + H2; ri = r[i]
    ap = lambda D, u: sum(w * u[3 + o:n - 3 + o] for o, w in D.items())
    def rhs(y):
        u, p = y; d = np.zeros_like(y); k = ap(D6, u); d[0, i] = p[i] + diss / 64 / h * k
        rest = 2 * H2 * ap(D1, p) / h + 2 / ri**2 * p[i] + (1 - H2) * ap(D2, u) / h**2 + (2 / ri - 2 / ri**2) * ap(D1, u) / h + 48 / ri**6 * W[i]
        d[1, i] = rest / g + (H2 / g) ** 2 * k / 12 / h**2 + diss / 64 / h * ap(D6, p); d[:, :3] = d[:, 3:4]; return d
    y = np.zeros((2, n)); dt = h / 4; out = []; k = int(np.floor((rh - r[0]) / h + 1e-9)); t = (rh - r[k]) / h; L = (-t * (t - 1) * (t - 2) / 6, (t + 1) * (t - 1) * (t - 2) / 2, -(t + 1) * t * (t - 2) / 2, (t + 1) * t * (t - 1) / 6)
    for m in range(int(round(T / dt)) + 1):
        if m and m % int(round(10 / dt)) == 0: out.append(100 * (sum(l * y[0, k - 1 + j] for j, l in enumerate(L)) / exact(rh) - 1))
        a = rhs(y); b = rhs(y + dt / 2 * a); c = rhs(y + dt / 2 * b); e = rhs(y + dt * c); y = y + dt / 6 * (a + 2 * b + 2 * c + e)
    return out


if __name__ == "__main__":
    off = (np.arange(16) + 0.5) / 16; show = lambda v: f"mean {np.mean(v):+.3f}, from {min(v):+.3f} to {max(v):+.3f}"
    print("The error of the settled field on the horizon in %, over sixteen places of the grid's points against the horizon. Without spin; the zone and the cut-out keep the distances to the horizon that they have at the spin named.")
    for name, zone, cut in (("spin 0.6", (1.5, 1.9), 1.25), ("spin 0.5", (1.434, 1.834), 1.184), ("no spin, check 9", (1.5, 1.9), 1.1)):
        for h in (0.1, 1 / 15, 0.05, 0.025): print(f"  {name:17s} h {h:.4f}: as in Roemer {show([settled(h, q, zone, cut) for q in off])}")
    print("check by evolution, no spin, check 9's zone and cut-out, points on the horizon (place 0) and half-way (0.5):")
    for h in (0.1, 1 / 15):
        for q in (1e-9, 0.5): print(f"  h {h:.4f}, place {q:.1f}: settled {settled(h, q, (1.5, 1.9), 1.1):+.3f}; evolved, every 10M " + " ".join(f"{v:+.3f}" for v in evolved(h, q, (1.5, 1.9), 1.1)))
    print("  Roemer's run of this case in three dimensions has -0.35 at h 0.1: this line overstates the size about twenty times and has the other sign. It shows what can happen, not how much.")
    z, c = (1.5, 1.9), 1.25
    for h in (0.1, 1 / 15):
        for name, kw in (("no switch-off", dict(bare=True)), ("shift term off", dict(shift=False)), ("dissipation 0.25", dict(diss=0.25)), ("dissipation 0", dict(diss=0.0)), ("both off", dict(diss=0.0, shift=False))): print(f"  spin 0.6          h {h:.4f}: {name:16s} {show([settled(h, q, z, c, **kw) for q in off])}")
        for zz in ((1.2, 1.6), (1.3, 1.7), (1.4, 1.8)): print(f"  spin 0.6          h {h:.4f}: zone moved in by {1.9-zz[1]:.1f}M {show([settled(h, q, zz, c) for q in off])}")
        print(f"  spin 0.6          h {h:.4f}: cut-out 0.1M smaller {show([settled(h, q, z, c - 0.1) for q in off])}")
