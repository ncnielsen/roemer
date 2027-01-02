"""A real scalar field on the fixed metric of a spinning black hole.

box(phi) + lambda W(r) G = 0 on Kerr in Kerr-Schild coordinates, M = 1, spin
along z, on nested cubic boxes.  See README.md for equations and choices.
Needs numpy and numba only.  Loops in parallel have no sums across threads, so
the numbers are the same for any thread count.
"""
import argparse
import os
import sys
import time


def parser():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--a", type=float, default=0.6)
    p.add_argument("--rc", type=float, default=1.05)
    p.add_argument("--r1", type=float, default=1.3)
    p.add_argument("--r2", type=float, default=1.7)
    p.add_argument("--N", type=int, default=65)
    p.add_argument("--h", default="0.1", help="finest spacing; a fraction such as 1/15 is allowed")
    p.add_argument("--boxes", type=int, default=6)
    p.add_argument("--tend", type=float, default=100.8)
    p.add_argument("--every", type=float, default=1.6)
    p.add_argument("--lam", type=float, default=1e-3)
    p.add_argument("--sigma", type=float, default=0.5, help="dissipation; 0 switches it off")
    p.add_argument("--shift-term", choices=["on", "off"], default="on")
    p.add_argument("--inside", choices=["cut", "fill"], default="cut",
                   help="cut: cut-out with copied rates; fill: smooth interior, no cut-out")
    p.add_argument("--direction", choices=["A", "B"], default="A")
    p.add_argument("--gamma", choices=["fd", "exact"], default="fd")
    p.add_argument("--window", choices=["on", "off"], default="on", help="off: W = 1 throughout")
    p.add_argument("--aside", type=float, default=0.0,
                   help="move all points by this many finest spacings along x, y and z")
    p.add_argument("--corners", choices=["own_stencils", "read", "lack"],
                   default="own_stencils",
                   help="mixed differences beside the cut-out. own_stencils: each inner difference "
                        "uses the stencil of its own point; read: centred, reading the zeros in "
                        "the cut-out; lack: such a point copies its rates as well")
    p.add_argument("--form", choices=["p", "q"], default="p",
                   help="second variable: p = dphi/dt, or q = dphi/dt - beta^i d_i phi")
    p.add_argument("--advection", choices=["centred", "lopsided"], default="centred",
                   help="differences of beta^i d_i, form q only; lopsided: offsets -1..3 outwards")
    p.add_argument("--sigma-inside", type=float, default=None,
                   help="dissipation from 0.9 r+ inwards, smoothly from --sigma at r+")
    p.add_argument("--start", choices=["zero", "settled"], default="zero",
                   help="settled: begin with the exact settled field (needs --window off, a cut-out)")
    p.add_argument("--watch", action="store_true",
                   help="one more column: the largest change of phi since the last row, over all "
                        "evolved points of the finest box")
    p.add_argument("--threads", type=int, default=int(os.environ.get("NUMBA_NUM_THREADS", "1")))
    p.add_argument("--out", default="case.csv")
    p.add_argument("--save-minutes", type=float, default=10.0)
    p.add_argument("--stop-at", type=float, default=None,
                   help="save the state and stop at this time (for the test of resuming)")
    return p


if __name__ == "__main__":
    ARGS = parser().parse_args()
    os.environ["NUMBA_NUM_THREADS"] = str(ARGS.threads)

import numpy as np
from numba import njit, prange

NF = 11   # coefficients a point: 2H, A, lx, ly, lz, Gt, Gx, Gy, Gz, source, shift term of form q
GAMMA0 = 1.0   # damping rate in the middle of the filled interior


# ---------------------------------------------------------------- the metric
@njit(cache=True)
def kerr_r(x, y, z, a):
    rho = x * x + y * y + z * z - a * a
    root = np.sqrt(rho * rho + 4 * a * a * z * z)
    if rho >= 0:
        return np.sqrt(0.5 * (rho + root))
    return np.sqrt(2 * a * a * z * z / (root - rho))


@njit(cache=True)
def blend(r, rb):
    """Septic step in r: 0 at r = 0, 1 for r >= rb; returns value and slope."""
    if rb <= 0 or r >= rb:
        return 1.0, 0.0
    s = r / rb
    return (s**4 * (35 - 84 * s + 70 * s * s - 20 * s**3),
            140 * s**3 * (1 - s)**3 / rb)


@njit(cache=True)
def ks(x, y, z, a, mass, rb):
    """2H (times the blend), l^i, and the factor f of Gamma^a = f l^a."""
    r = kerr_r(x, y, z, a)
    if r < 1e-10:
        return 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0
    sig = r * r + a * a * (z / r)**2
    w, dw = blend(r, rb)
    h2 = 2 * mass * r / sig
    d = r * r + a * a
    f = 2 * mass / sig * w + h2 * dw
    return h2 * w, (r * x + a * y) / d, (r * y - a * x) / d, z / r, f, r, w


@njit(cache=True)
def gauss_bonnet(r, c, a, mass):
    y2 = (a * c)**2
    s = r * r + y2
    return 48 * mass**2 * (r * r - y2) * (s * s - 16 * r * r * y2) / s**6


@njit(cache=True)
def lower(x, y, z, a, mass, rb, g):
    h2, lx, ly, lz, f, r, w = ks(x, y, z, a, mass, rb)
    l = (1.0, lx, ly, lz)
    for i in range(4):
        for j in range(4):
            g[i, j] = h2 * l[i] * l[j]
        g[i, i] += 1.0
    g[0, 0] -= 2.0


@njit(cache=True)
def gamma_fd(x, y, z, h, a, mass, rb, out):
    """Gamma^a from fourth-order centred differences of the exact g_ab."""
    dg = np.zeros((4, 4, 4))
    g = np.zeros((4, 4))
    for d in range(3):
        for s, c in ((-2, 1 / 12), (-1, -8 / 12), (1, 8 / 12), (2, -1 / 12)):
            e = (s * h * (d == 0), s * h * (d == 1), s * h * (d == 2))
            lower(x + e[0], y + e[1], z + e[2], a, mass, rb, g)
            dg[d + 1] += c / h * g
    h2, lx, ly, lz, f, r, w = ks(x, y, z, a, mass, rb)
    l = (-1.0, lx, ly, lz)
    up = np.zeros((4, 4))
    for i in range(4):
        for j in range(4):
            up[i, j] = -h2 * l[i] * l[j]
        up[i, i] += 1.0
    up[0, 0] -= 2.0
    low = np.zeros(4)
    for d in range(4):
        for b in range(4):
            for c in range(4):
                low[d] += up[b, c] * (dg[b, c, d] - 0.5 * dg[d, b, c])
    for i in range(4):
        out[i] = 0.0
        for d in range(4):
            out[i] += up[i, d] * low[d]


@njit(parallel=True, cache=True)
def coefficients(xs, h, a, mass, rb, r1, r2, window, lam, fd, fill, C, damp):
    n = xs.size
    for i in prange(n):
        gam = np.zeros(4)
        for j in range(n):
            for k in range(n):
                x, y, z = xs[i], xs[j], xs[k]
                h2, lx, ly, lz, f, r, w = ks(x, y, z, a, mass, rb)
                if fd:
                    gamma_fd(x, y, z, h, a, mass, rb, gam)
                else:
                    gam[0], gam[1], gam[2], gam[3] = -f, f * lx, f * ly, f * lz
                src = 0.0
                if r > 1e-10 and mass > 0:
                    W = 1.0
                    if window:
                        s = min(1.0, max(0.0, (r - r1) / (r2 - r1)))
                        W = s**3 * (10 - 15 * s + 6 * s * s)
                    if W * w > 0:
                        src = lam * W * w * gauss_bonnet(r, z / r, a, mass)
                C[0, i, j, k] = h2
                C[1, i, j, k] = 1 / (1 + h2)
                C[2, i, j, k] = lx
                C[3, i, j, k] = ly
                C[4, i, j, k] = lz
                for q in range(4):
                    C[5 + q, i, j, k] = gam[q]
                C[9, i, j, k] = src
                if r > 1e-10:       # beta^j d_j beta^i = C[10] l^i; slope of 2H along l
                    sig = r * r + a * a * (z / r)**2
                    C[10, i, j, k] = h2 * (f - 4 * mass * r * r * w / sig**2) / (1 + h2)**3
                if fill:
                    damp[i, j, k] = GAMMA0 * (1 - w)


@njit(parallel=True, cache=True)
def dissipation(xs, a, rp, outside, inside):
    n = xs.size
    out = np.full((n, n, n), outside)
    if inside != outside:
        for i in prange(n):
            for j in range(n):
                for k in range(n):
                    s = min(1.0, max(0.0, (rp - kerr_r(xs[i], xs[j], xs[k], a)) / (0.1 * rp)))
                    out[i, j, k] += (inside - outside) * s**3 * (10 - 15 * s + 6 * s * s)
    return out


# ------------------------------------------------- who is cut out, who copies
def null_direction(x, y, z, a):
    h2, lx, ly, lz, f, r, w = ks(x, y, z, a, 1.0, 0.0)
    v = np.array([lx, ly, lz])
    best, s = -2.0, None
    for i in (-1, 0, 1):
        for j in (-1, 0, 1):
            for k in (-1, 0, 1):
                if i or j or k:
                    c = (v @ np.array([i, j, k])) / np.sqrt(i * i + j * j + k * k)
                    if c > best + 1e-12:
                        best, s = c, (i, j, k)
    return s


def cut_out(xs, a, rc, direction, corners):
    """Masks and lists: cut points, pairs (point that copies, point copied), and the
    points with rates of their own whose centred mixed differences touch the cut-out."""
    n = xs.size
    x, y, z = np.meshgrid(xs, xs, xs, indexing="ij", sparse=True)
    live = ~(x * x + y * y + z * z < rc * rc)
    near = np.zeros((3, 2) + live.shape, bool)      # lacks a point: axis, side
    for ax in range(3):
        for side, sg in ((0, -1), (1, 1)):
            for m in (1, 2, 3):
                near[ax, side] |= ~np.roll(live, -sg * m, axis=ax)
    lacks = near.any(axis=(0, 1))
    corner = np.zeros(live.shape, bool)
    for p, q in ((0, 1), (0, 2), (1, 2)):
        for m in (-2, -1, 1, 2):
            for o in (-2, -1, 1, 2):
                corner |= ~np.roll(live, (m, o), axis=(p, q))
    info = {"cut": int((~live).sum()), "corner_only": int((live & ~lacks & corner).sum())}
    bad = lacks | corner if corners == "lack" else lacks
    pairs, unknown, steps = [], 0, [0] * 13
    for i, j, k in np.argwhere(live & bad):
        p = np.array([i, j, k])
        if direction == "A":
            s = np.zeros(3, int)
            for ax in range(3):
                lo, hi = near[ax, 0][i, j, k], near[ax, 1][i, j, k]
                if lo or hi:
                    s[ax] = 1 if xs[p[ax]] > 0 else -1
            if not s.any():     # only with corners = lack: outwards along all axes off centre
                s = np.sign(np.round(xs[p] / (xs[1] - xs[0]), 9)).astype(int)
            limit = 4
        else:
            s = np.array(null_direction(xs[i], xs[j], xs[k], a))
            limit = 12
        for m in range(1, limit + 1):
            q = p + m * s
            if q.min() < 3 or q.max() > n - 4:
                unknown += 1
                break
            if live[tuple(q)] and not bad[tuple(q)]:
                pairs.append((i, j, k, *q))
                steps[m] += 1
                break
        else:
            unknown += 1
    info.update(copying=len(pairs), no_source=unknown, steps=steps[1:])
    return live, np.argwhere(~live).astype(np.int64), \
        np.array(pairs, np.int64).reshape(-1, 6), \
        np.argwhere(live & ~lacks & corner).astype(np.int64), info


# --------------------------------------------------------------- the equation
@njit(cache=True, inline="always")
def point_rates(f, p, C, i, j, k, h, dsig, sh, fxy, fxz, fyz):
    """Both rates at one point; its mixed differences are given."""
    d1 = 1 / (12 * h)
    d2 = 1 / (12 * h * h)
    dis = dsig[i, j, k] / (64 * h)
    f0 = f[i, j, k]
    p0 = p[i, j, k]
    fx1, fx2 = f[i+1, j, k] + f[i-1, j, k], f[i+2, j, k] + f[i-2, j, k]
    fy1, fy2 = f[i, j+1, k] + f[i, j-1, k], f[i, j+2, k] + f[i, j-2, k]
    fz1, fz2 = f[i, j, k+1] + f[i, j, k-1], f[i, j, k+2] + f[i, j, k-2]
    fx = d1 * (8 * (f[i+1, j, k] - f[i-1, j, k]) - (f[i+2, j, k] - f[i-2, j, k]))
    fy = d1 * (8 * (f[i, j+1, k] - f[i, j-1, k]) - (f[i, j+2, k] - f[i, j-2, k]))
    fz = d1 * (8 * (f[i, j, k+1] - f[i, j, k-1]) - (f[i, j, k+2] - f[i, j, k-2]))
    px = d1 * (8 * (p[i+1, j, k] - p[i-1, j, k]) - (p[i+2, j, k] - p[i-2, j, k]))
    py = d1 * (8 * (p[i, j+1, k] - p[i, j-1, k]) - (p[i, j+2, k] - p[i, j-2, k]))
    pz = d1 * (8 * (p[i, j, k+1] - p[i, j, k-1]) - (p[i, j, k+2] - p[i, j, k-2]))
    fxx = d2 * (16 * fx1 - fx2 - 30 * f0)
    fyy = d2 * (16 * fy1 - fy2 - 30 * f0)
    fzz = d2 * (16 * fz1 - fz2 - 30 * f0)
    h2, A = C[0, i, j, k], C[1, i, j, k]
    lx, ly, lz = C[2, i, j, k], C[3, i, j, k], C[4, i, j, k]
    # sixth differences for the dissipation and the shift term
    sx = (f[i+3, j, k] + f[i-3, j, k]) - 6 * fx2 + 15 * fx1 - 20 * f0
    sy = (f[i, j+3, k] + f[i, j-3, k]) - 6 * fy2 + 15 * fy1 - 20 * f0
    sz = (f[i, j, k+3] + f[i, j, k-3]) - 6 * fz2 + 15 * fz1 - 20 * f0
    sp = ((p[i+3, j, k] + p[i-3, j, k]) + (p[i, j+3, k] + p[i, j-3, k])
          + (p[i, j, k+3] + p[i, j, k-3])
          - 6 * ((p[i+2, j, k] + p[i-2, j, k]) + (p[i, j+2, k] + p[i, j-2, k])
                 + (p[i, j, k+2] + p[i, j, k-2]))
          + 15 * ((p[i+1, j, k] + p[i-1, j, k]) + (p[i, j+1, k] + p[i, j-1, k])
                  + (p[i, j, k+1] + p[i, j, k-1])) - 60 * p0)
    b = A * h2                      # beta^i = b l^i
    box = (2 * h2 * (lx * px + ly * py + lz * pz) + fxx + fyy + fzz
           - h2 * (lx * lx * fxx + ly * ly * fyy + lz * lz * fzz
                   + 2 * (lx * ly * fxy + lx * lz * fxz + ly * lz * fyz))
           - C[5, i, j, k] * p0 - C[6, i, j, k] * fx - C[7, i, j, k] * fy
           - C[8, i, j, k] * fz + C[9, i, j, k])
    return (p0 + dis * (sx + sy + sz),
            A * box + dis * sp + sh * b * b
            * (lx * lx * sx + ly * ly * sy + lz * lz * sz))


@njit(parallel=True, cache=True)
def rates(u, C, damp, h, dsig, shift, fill, K):
    n = u.shape[1]
    f, p = u[0], u[1]
    dm = (1 / (12 * h))**2
    sh = 1 / (12 * h * h) if shift else 0.0
    for i in prange(3, n - 3):
        for j in range(3, n - 3):
            for k in range(3, n - 3):
                fxy = dm * (
                    64 * (f[i+1, j+1, k] - f[i+1, j-1, k] - f[i-1, j+1, k] + f[i-1, j-1, k])
                    - 8 * (f[i+1, j+2, k] - f[i+1, j-2, k] - f[i-1, j+2, k] + f[i-1, j-2, k]
                           + f[i+2, j+1, k] - f[i+2, j-1, k] - f[i-2, j+1, k] + f[i-2, j-1, k])
                    + f[i+2, j+2, k] - f[i+2, j-2, k] - f[i-2, j+2, k] + f[i-2, j-2, k])
                fxz = dm * (
                    64 * (f[i+1, j, k+1] - f[i+1, j, k-1] - f[i-1, j, k+1] + f[i-1, j, k-1])
                    - 8 * (f[i+1, j, k+2] - f[i+1, j, k-2] - f[i-1, j, k+2] + f[i-1, j, k-2]
                           + f[i+2, j, k+1] - f[i+2, j, k-1] - f[i-2, j, k+1] + f[i-2, j, k-1])
                    + f[i+2, j, k+2] - f[i+2, j, k-2] - f[i-2, j, k+2] + f[i-2, j, k-2])
                fyz = dm * (
                    64 * (f[i, j+1, k+1] - f[i, j+1, k-1] - f[i, j-1, k+1] + f[i, j-1, k-1])
                    - 8 * (f[i, j+1, k+2] - f[i, j+1, k-2] - f[i, j-1, k+2] + f[i, j-1, k-2]
                           + f[i, j+2, k+1] - f[i, j+2, k-1] - f[i, j-2, k+1] + f[i, j-2, k-1])
                    + f[i, j+2, k+2] - f[i, j+2, k-2] - f[i, j-2, k+2] + f[i, j-2, k-2])
                K[0, i, j, k], K[1, i, j, k] = point_rates(
                    f, p, C, i, j, k, h, dsig, sh, fxy, fxz, fyz)
        if fill:
            for j in range(3, n - 3):
                for k in range(3, n - 3):
                    K[0, i, j, k] -= damp[i, j, k] * f[i, j, k]
                    K[1, i, j, k] -= damp[i, j, k] * p[i, j, k]


# First differences on five points, times 12 h: where each starts, and its weights.
# 0 centred; 1, 2: one or no evolved point on the lower side; 3, 4: on the upper side.
START = np.array([-2, -1, 0, -3, -4])
WEIGHT = np.array([[1.0, -8, 0, 8, -1], [-3, -10, 18, -6, 1], [-25, 48, -36, 16, -3],
                   [-1, 6, -18, 10, 3], [3, -16, 36, -48, 25]])
OUTER = ((-2, 1.0), (-1, -8.0), (1, 8.0), (2, -1.0))      # the outer, centred difference
PAIRS = ((0, 1), (0, 2), (1, 2))


def own_stencils(live, points):
    """For each point, pair of axes and point Q of the outer difference: Q's stencil."""
    kind = np.zeros((len(points), 3, 4), np.int64)
    for m, p in enumerate(points):
        for c, (a, b) in enumerate(PAIRS):
            for e, (o, _) in enumerate(OUTER):
                q = p.copy()
                q[a] += o

                def evolved(s):
                    v = q.copy()
                    v[b] += s
                    return live[tuple(v)]
                low = 0 if not evolved(-1) else 1 if not evolved(-2) else 2
                up = 0 if not evolved(1) else 1 if not evolved(2) else 2
                t = 0 if low == up == 2 else 2 - low if low < 2 else 4 - up
                if not evolved(0) or not all(
                        evolved(START[t] + x) for x in range(5) if WEIGHT[t, x]):
                    raise SystemExit("a mixed difference finds no stencil of evolved points")
                kind[m, c, e] = t
    return kind


@njit(cache=True)
def rates_beside(u, C, h, dsig, shift, points, kind, K):
    """Again the rates of the points whose centred mixed differences touch the cut-out."""
    f, p = u[0], u[1]
    sh = 1 / (12 * h * h) if shift else 0.0
    mixed = np.zeros(3)
    for m in range(points.shape[0]):
        i, j, k = points[m]
        for c in range(3):
            a, b = PAIRS[c]
            total = 0.0
            for e in range(4):
                o, w = OUTER[e]
                t = kind[m, c, e]
                inner = 0.0
                for x in range(5):
                    if WEIGHT[t, x] != 0:
                        s = START[t] + x
                        inner += WEIGHT[t, x] * f[i + o * (a == 0),
                                                  j + o * (a == 1) + s * (b == 1),
                                                  k + s * (b == 2)]
                total += w * inner
            mixed[c] = total / (144 * h * h)
        K[0, i, j, k], K[1, i, j, k] = point_rates(
            f, p, C, i, j, k, h, dsig, sh, mixed[0], mixed[1], mixed[2])


# Form q: q = dphi/dt - beta^i d_i phi, so that the second differences carry the
# metric of the slice, which is positive also inside the horizon.
@njit(cache=True, inline="always")
def along(m3, m2, m1, v0, p1, p2, p3, l, up):
    """12 h l d v along one axis, and the sixth difference.

    The lopsided difference (-3, -10, 18, -6, 1) at -1..3, turned outwards, is an
    odd part plus half the sixth difference with the sign of l.
    """
    d6 = (p3 + m3) - 6 * (p2 + m2) + 15 * (p1 + m1) - 20 * v0
    if up:
        return l * (10.5 * (p1 - m1) - 3 * (p2 - m2) + 0.5 * (p3 - m3)) + abs(l) * 0.5 * d6, d6
    return l * (8 * (p1 - m1) - (p2 - m2)), d6


@njit(cache=True, inline="always")
def advect(v, i, j, k, lx, ly, lz, up):
    x, sx = along(v[i-3, j, k], v[i-2, j, k], v[i-1, j, k], v[i, j, k],
                  v[i+1, j, k], v[i+2, j, k], v[i+3, j, k], lx, up)
    y, sy = along(v[i, j-3, k], v[i, j-2, k], v[i, j-1, k], v[i, j, k],
                  v[i, j+1, k], v[i, j+2, k], v[i, j+3, k], ly, up)
    z, sz = along(v[i, j, k-3], v[i, j, k-2], v[i, j, k-1], v[i, j, k],
                  v[i, j, k+1], v[i, j, k+2], v[i, j, k+3], lz, up)
    return x + y + z, sx + sy + sz


@njit(cache=True, inline="always")
def point_rates_q(f, q, C, i, j, k, h, dsig, up, fxy, fxz, fyz):
    d1 = 1 / (12 * h)
    dis = dsig[i, j, k] / (64 * h)
    h2, A = C[0, i, j, k], C[1, i, j, k]
    lx, ly, lz = C[2, i, j, k], C[3, i, j, k], C[4, i, j, k]
    b = A * h2                      # beta^i = b l^i
    fx = 8 * (f[i+1, j, k] - f[i-1, j, k]) - (f[i+2, j, k] - f[i-2, j, k])
    fy = 8 * (f[i, j+1, k] - f[i, j-1, k]) - (f[i, j+2, k] - f[i, j-2, k])
    fz = 8 * (f[i, j, k+1] - f[i, j, k-1]) - (f[i, j, k+2] - f[i, j, k-2])
    fa, f6 = advect(f, i, j, k, lx, ly, lz, up)
    qa, q6 = advect(q, i, j, k, lx, ly, lz, up)
    f30 = 30 * f[i, j, k]
    fxx = d1 / h * (16 * (f[i+1, j, k] + f[i-1, j, k]) - (f[i+2, j, k] + f[i-2, j, k]) - f30)
    fyy = d1 / h * (16 * (f[i, j+1, k] + f[i, j-1, k]) - (f[i, j+2, k] + f[i, j-2, k]) - f30)
    fzz = d1 / h * (16 * (f[i, j, k+1] + f[i, j, k-1]) - (f[i, j, k+2] + f[i, j, k-2]) - f30)
    k0 = q[i, j, k] + b * d1 * fa
    space = (fxx + fyy + fzz
             - b * (lx * lx * fxx + ly * ly * fyy + lz * lz * fzz
                    + 2 * (lx * ly * fxy + lx * lz * fxz + ly * lz * fyz)))
    k1 = (b * d1 * qa
          + A * (space - C[5, i, j, k] * k0 + C[9, i, j, k]
                 - d1 * (C[6, i, j, k] * fx + C[7, i, j, k] * fy + C[8, i, j, k] * fz))
          + C[10, i, j, k] * d1 * (lx * fx + ly * fy + lz * fz))
    return k0 + dis * f6, k1 + dis * q6


@njit(parallel=True, cache=True)
def rates_q(u, C, damp, h, dsig, up, fill, K):
    n = u.shape[1]
    f, p = u[0], u[1]
    dm = (1 / (12 * h))**2
    for i in prange(3, n - 3):
        for j in range(3, n - 3):
            for k in range(3, n - 3):
                fxy = dm * (
                    64 * (f[i+1, j+1, k] - f[i+1, j-1, k] - f[i-1, j+1, k] + f[i-1, j-1, k])
                    - 8 * (f[i+1, j+2, k] - f[i+1, j-2, k] - f[i-1, j+2, k] + f[i-1, j-2, k]
                           + f[i+2, j+1, k] - f[i+2, j-1, k] - f[i-2, j+1, k] + f[i-2, j-1, k])
                    + f[i+2, j+2, k] - f[i+2, j-2, k] - f[i-2, j+2, k] + f[i-2, j-2, k])
                fxz = dm * (
                    64 * (f[i+1, j, k+1] - f[i+1, j, k-1] - f[i-1, j, k+1] + f[i-1, j, k-1])
                    - 8 * (f[i+1, j, k+2] - f[i+1, j, k-2] - f[i-1, j, k+2] + f[i-1, j, k-2]
                           + f[i+2, j, k+1] - f[i+2, j, k-1] - f[i-2, j, k+1] + f[i-2, j, k-1])
                    + f[i+2, j, k+2] - f[i+2, j, k-2] - f[i-2, j, k+2] + f[i-2, j, k-2])
                fyz = dm * (
                    64 * (f[i, j+1, k+1] - f[i, j+1, k-1] - f[i, j-1, k+1] + f[i, j-1, k-1])
                    - 8 * (f[i, j+1, k+2] - f[i, j+1, k-2] - f[i, j-1, k+2] + f[i, j-1, k-2]
                           + f[i, j+2, k+1] - f[i, j+2, k-1] - f[i, j-2, k+1] + f[i, j-2, k-1])
                    + f[i, j+2, k+2] - f[i, j+2, k-2] - f[i, j-2, k+2] + f[i, j-2, k-2])
                K[0, i, j, k], K[1, i, j, k] = point_rates_q(
                    f, p, C, i, j, k, h, dsig, up, fxy, fxz, fyz)
        if fill:
            for j in range(3, n - 3):
                for k in range(3, n - 3):
                    K[0, i, j, k] -= damp[i, j, k] * f[i, j, k]
                    K[1, i, j, k] -= damp[i, j, k] * p[i, j, k]


@njit(cache=True)
def rates_beside_q(u, C, h, dsig, up, points, kind, K):
    """Again the rates of the points whose centred mixed differences touch the cut-out."""
    f, p = u[0], u[1]
    mixed = np.zeros(3)
    for m in range(points.shape[0]):
        i, j, k = points[m]
        for c in range(3):
            a, b = PAIRS[c]
            total = 0.0
            for e in range(4):
                o, w = OUTER[e]
                t = kind[m, c, e]
                inner = 0.0
                for x in range(5):
                    if WEIGHT[t, x] != 0:
                        s = START[t] + x
                        inner += WEIGHT[t, x] * f[i + o * (a == 0),
                                                  j + o * (a == 1) + s * (b == 1),
                                                  k + s * (b == 2)]
                total += w * inner
            mixed[c] = total / (144 * h * h)
        K[0, i, j, k], K[1, i, j, k] = point_rates_q(
            f, p, C, i, j, k, h, dsig, up, mixed[0], mixed[1], mixed[2])


@njit(cache=True)
def repair(K, cut, pairs):
    for m in range(cut.shape[0]):
        K[0, cut[m, 0], cut[m, 1], cut[m, 2]] = 0.0
        K[1, cut[m, 0], cut[m, 1], cut[m, 2]] = 0.0
    for m in range(pairs.shape[0]):
        i, j, k, q, r, s = pairs[m]
        K[0, i, j, k] = K[0, q, r, s]
        K[1, i, j, k] = K[1, q, r, s]


OFF = np.array([[-25 / 12, 4, -3, 4 / 3, -1 / 4], [-1 / 4, -5 / 6, 3 / 2, -1 / 2, 1 / 12]])


@njit(cache=True)
def edge_slope(v, m, n):
    if m < 2:
        return (OFF[m, 0] * v[0] + OFF[m, 1] * v[1] + OFF[m, 2] * v[2]
                + OFF[m, 3] * v[3] + OFF[m, 4] * v[4])
    if m > n - 3:
        q = n - 1 - m
        return -(OFF[q, 0] * v[n-1] + OFF[q, 1] * v[n-2] + OFF[q, 2] * v[n-3]
                 + OFF[q, 3] * v[n-4] + OFF[q, 4] * v[n-5])
    return (8 * (v[m+1] - v[m-1]) - (v[m+2] - v[m-2])) / 12


@njit(parallel=True, cache=True)
def outer_edge(u, xs, h, K):
    n = xs.size
    for i in prange(n):
        for j in range(n):
            inner = 3 <= i < n - 3 and 3 <= j < n - 3
            for k in range(n):
                if inner and 3 <= k < n - 3:
                    continue
                x, y, z = xs[i], xs[j], xs[k]
                r = np.sqrt(x * x + y * y + z * z)
                for q in range(2):
                    K[q, i, j, k] = -(x * edge_slope(u[q, :, j, k], i, n)
                                      + y * edge_slope(u[q, i, :, k], j, n)
                                      + z * edge_slope(u[q, i, j, :], k, n)) / (r * h) \
                        - u[q, i, j, k] / r


# ------------------------------------------------------ between the boxes, time
@njit(parallel=True, cache=True)
def combine(out, u, K, c):
    for i in prange(u.shape[1]):
        for q in range(2):
            for j in range(u.shape[2]):
                for k in range(u.shape[3]):
                    out[q, i, j, k] = u[q, i, j, k] + c * K[q, i, j, k]


@njit(parallel=True, cache=True)
def ghost_poly(old, k1, new, dt, ghosts, out):
    """Cubic interpolation in space of u(theta) = P0 + theta P1 + theta^2 P2."""
    n = old.shape[1]
    half = (n - 1) // 2
    w = np.array([[0.0, 1.0, 0.0, 0.0], [-1 / 16, 9 / 16, 9 / 16, -1 / 16]])
    for m in prange(ghosts.shape[0]):
        o0, o1, o2 = ghosts[m, 0] - half, ghosts[m, 1] - half, ghosts[m, 2] - half
        b0, b1, b2 = o0 // 2 + half - 1, o1 // 2 + half - 1, o2 // 2 + half - 1
        w0, w1, w2 = w[o0 % 2], w[o1 % 2], w[o2 % 2]
        for q in range(2):
            a0 = a1 = a2 = 0.0
            for i in range(4):
                if w0[i] == 0:
                    continue
                for j in range(4):
                    if w1[j] == 0:
                        continue
                    for k in range(4):
                        c = w0[i] * w1[j] * w2[k]
                        if c == 0:
                            continue
                        v0 = old[q, b0+i, b1+j, b2+k]
                        v1 = dt * k1[q, b0+i, b1+j, b2+k]
                        a0 += c * v0
                        a1 += c * v1
                        a2 += c * (new[q, b0+i, b1+j, b2+k] - v0 - v1)
            out[m, q, 0], out[m, q, 1], out[m, q, 2] = a0, a1, a2


@njit(parallel=True, cache=True)
def fill_ghosts(u, ghosts, poly, th):
    for m in prange(ghosts.shape[0]):
        for q in range(2):
            u[q, ghosts[m, 0], ghosts[m, 1], ghosts[m, 2]] = (
                poly[m, q, 0] + th * (poly[m, q, 1] + th * poly[m, q, 2]))


@njit(parallel=True, cache=True)
def restrict(big, small, margin):
    """The larger box takes values where points coincide, `margin` small points from the edge."""
    n = big.shape[1]
    half = (n - 1) // 2
    m = (half - margin) // 2
    for i in prange(-m, m + 1):
        for q in range(2):
            for j in range(-m, m + 1):
                for k in range(-m, m + 1):
                    big[q, half+i, half+j, half+k] = small[q, half+2*i, half+2*j, half+2*k]


MARGIN = 6


class Box:
    pass


class Run:
    """All boxes; box 0 is the largest, the last one the finest."""

    def __init__(self, o, h, mass=1.0, log=print):
        n = o.N
        if n % 4 != 1:
            raise SystemExit("N must be 4 m + 1, so that points of two boxes coincide")
        half = (n - 1) // 2
        self.o, self.h, self.t, self.steps = o, h, 0.0, 0
        self.boxes = []
        fill = o.inside == "fill"
        rb = 0.0
        if fill and mass > 0:
            rb = np.sqrt(o.rc**2 - o.a**2)      # this spheroid lies inside the sphere r_c
        idx = np.arange(n)
        edge = (idx < 3) | (idx >= n - 3)
        g = edge[:, None, None] | edge[None, :, None] | edge[None, None, :]
        self.ghosts = np.argwhere(g).astype(np.int64)
        rp = 1 + np.sqrt(1 - o.a**2)
        for lev in range(o.boxes):
            b = Box()
            b.h = h * 2**(o.boxes - 1 - lev)
            b.xs = (idx - half) * b.h + o.aside * h
            b.C = np.zeros((NF, n, n, n))
            b.damp = np.zeros((n, n, n)) if fill else np.zeros((1, 1, 1))
            coefficients(b.xs, b.h, o.a, mass, rb, o.r1, o.r2, o.window == "on", o.lam,
                         o.gamma == "fd", fill, b.C, b.damp)
            b.dsig = dissipation(b.xs, o.a, rp, o.sigma,
                                 o.sigma if o.sigma_inside is None else o.sigma_inside)
            b.beside = np.zeros((0, 3), np.int64)
            if fill or mass == 0:
                b.live = np.ones((n, n, n), bool)
                b.cut, b.pairs = np.zeros((0, 3), np.int64), np.zeros((0, 6), np.int64)
            else:
                b.live, b.cut, b.pairs, beside, info = cut_out(
                    b.xs, o.a, o.rc, o.direction, o.corners)
                if o.corners == "own_stencils":
                    b.beside = beside
                log(f"# spacing {b.h:g}: {info}")
                if info["no_source"]:
                    raise SystemExit("a point finds no point to copy from")
            b.kind = own_stencils(b.live, b.beside)
            if not np.isfinite(b.C).all():
                raise SystemExit("a coefficient is not finite")
            b.u = np.zeros((2, n, n, n))
            b.old, b.k1, b.K, b.tmp, b.acc = (np.zeros_like(b.u) for _ in range(5))
            b.poly = np.zeros((len(self.ghosts), 2, 3)) if lev else None
            self.boxes.append(b)

    def rate(self, lev, u, K):
        b, o = self.boxes[lev], self.o
        one, beside, switch = (rates, rates_beside, o.shift_term == "on") if o.form == "p" else \
            (rates_q, rates_beside_q, o.advection == "lopsided")
        one(u, b.C, b.damp, b.h, b.dsig, switch, o.inside == "fill", K)
        beside(u, b.C, b.h, b.dsig, switch, b.beside, b.kind, K)
        if lev == 0:
            outer_edge(u, b.xs, b.h, K)
        repair(K, b.cut, b.pairs)

    def step(self, lev, th0=0.0):
        """One RK4 step; th0 is the start within the step of the next larger box."""
        b = self.boxes[lev]
        dt = b.h / 4
        g = self.ghosts
        b.old[:] = b.u
        b.acc[:] = b.u
        stage = b.u
        for c, wt, nxt in ((0, 1 / 6, .5), (.5, 1 / 3, .5), (.5, 1 / 3, 1), (1, 1 / 6, None)):
            if lev:
                fill_ghosts(stage, g, b.poly, th0 + 0.5 * c)
            K = b.k1 if c == 0 else b.K
            self.rate(lev, stage, K)
            combine(b.acc, b.acc, K, wt * dt)
            if nxt is not None:
                combine(b.tmp, b.old, K, nxt * dt)
                stage = b.tmp
        b.u, b.acc = b.acc, b.u
        if lev:
            fill_ghosts(b.u, g, b.poly, th0 + 0.5)
        if lev + 1 < len(self.boxes):
            s = self.boxes[lev + 1]
            ghost_poly(b.old, b.k1, b.u, dt, g, s.poly)
            self.step(lev + 1, 0.0)
            self.step(lev + 1, 0.5)
            restrict(b.u, s.u, MARGIN)

    def advance(self):
        self.step(0)
        self.steps += 1
        self.t = self.steps * self.boxes[0].h / 4


# ---------------------------------------------------------------- measurement
class Horizon:
    """Average over r = r+ with six-point Lagrange interpolation in the finest box.

    The area element of the horizon is (r+^2 + a^2) dc dphi, so Gauss weights in
    c and equal weights in the angle about the axis are the weights of the area.
    """

    def __init__(self, run, nc=24, nphi=48):
        a, b = run.o.a, run.boxes[-1]
        rp = 1 + np.sqrt(1 - a * a)
        c, w = np.polynomial.legendre.leggauss(nc)
        ph = 2 * np.pi * np.arange(nphi) / nphi
        rho = np.sqrt((rp * rp + a * a) * (1 - c * c))
        pts = np.stack([np.outer(rho, np.cos(ph)), np.outer(rho, np.sin(ph)),
                        np.outer(rp * c, np.ones(nphi))], -1).reshape(-1, 3)
        self.w = np.outer(w / 2, np.ones(nphi) / nphi).ravel()
        s = (pts - b.xs[0]) / b.h
        self.base = np.floor(s).astype(int) - 2
        n = b.xs.size
        if self.base.min() < 3 or self.base.max() + 5 > n - 4:
            raise SystemExit("the finest box is too small for the horizon")
        x = s - self.base
        self.lag = np.ones((3, len(pts), 6))
        for d in range(3):
            for i in range(6):
                for j in range(6):
                    if i != j:
                        self.lag[d, :, i] *= (x[:, d] - j) / (i - j)
        for i, j, k in self.base:
            if not b.live[i:i+6, j:j+6, k:k+6].all():
                raise SystemExit("a cut-out point would enter the interpolation at the horizon")

    def values(self, f):
        return np.array([np.einsum("i,j,k,ijk->", self.lag[0, m], self.lag[1, m], self.lag[2, m],
                                   f[i:i+6, j:j+6, k:k+6])
                         for m, (i, j, k) in enumerate(self.base)])

    def average(self, f):
        v = self.values(f)
        return float(self.w @ v), float(v.min()), float(v.max())


# --------------------------------------------------------------------- driver
def settled_start(run):
    from exact import Settled
    o = run.o
    if o.window != "off" or o.inside != "cut":
        raise SystemExit("the settled start needs --window off and a cut-out")
    field = Settled(o.a)
    for b in run.boxes:
        x, y, z = (v[b.live] for v in np.meshgrid(b.xs, b.xs, b.xs, indexing="ij"))
        rho = x * x + y * y + z * z - o.a**2
        r = np.sqrt(0.5 * (rho + np.sqrt(rho**2 + 4 * o.a**2 * z * z)))
        f, slope = field(r, z / r)
        b.u[0][b.live] = o.lam * f
        # beta^i d_i phi = 2H/(1 + 2H) dphi/dr, as c is constant along l
        if o.form == "q":
            b.u[1][b.live] = -o.lam * (b.C[0] * b.C[1])[b.live] * slope


def spacing(text):
    if "/" in text:
        p, q = text.split("/")
        return float(p) / float(q)
    return float(text)


def config(o):
    skip = ("threads", "out", "save_minutes", "stop_at")
    return " ".join(f"{k}={v}" for k, v in sorted(vars(o).items()) if k not in skip)


def write_atomic(path, text):
    with open(path + ".tmp", "w") as fh:
        fh.write(text)
    os.replace(path + ".tmp", path)


def write_csv(o, rows):
    write_atomic(o.out, f"# {config(o)}\ntime,average_over_lambda,min_over_lambda,"
                 "max_over_lambda" + (",largest_change_over_lambda" if o.watch else "") + "\n"
                 + "".join(f"{r[0]:.6f}," + ",".join(f"{v:.15e}" for v in r[1:]) + "\n"
                           for r in rows))


def main(o):
    if o.form == "p" and o.advection != "centred":
        raise SystemExit("lopsided differences need --form q")
    run = Run(o, spacing(o.h))
    hor = Horizon(run)
    dt = run.boxes[0].h / 4
    every = round(o.every / dt)
    if abs(every * dt - o.every) > 1e-9:
        raise SystemExit("the largest box has no whole number of steps between table rows")
    last = round(o.tend / dt)
    state = o.out + ".state.npz"
    fine = run.boxes[-1]
    if o.start == "settled" and not os.path.exists(state):
        settled_start(run)
    rows = [(0.0, *(v / o.lam for v in hor.average(fine.u[0])), *([0.0] if o.watch else []))]
    before = fine.u[0][fine.live] if o.watch else None
    if os.path.exists(state):
        with np.load(state) as s:
            if str(s["config"]) != config(o):
                raise SystemExit(f"{state} belongs to other settings")
            run.steps = int(s["steps"])
            rows = [tuple(r) for r in s["rows"]]
            for lev, b in enumerate(run.boxes):
                b.u[:] = s[f"u{lev}"]
            if o.watch:
                before = s["before"]
        run.t = run.steps * dt
        print(f"# resumed at {run.t:g} M", flush=True)

    def save():
        with open(state + ".tmp", "wb") as fh:
            np.savez(fh, config=config(o), steps=run.steps, rows=np.array(rows),
                     **({"before": before} if o.watch else {}),
                     **{f"u{l}": b.u for l, b in enumerate(run.boxes)})
        os.replace(state + ".tmp", state)

    first = run.steps
    began = saved = None
    while run.steps < last:
        run.advance()
        if began is None:       # the first step holds the compilation
            began = saved = time.monotonic()
            first = run.steps
        if run.steps % every == 0:
            v = hor.average(run.boxes[-1].u[0])
            row = [x / o.lam for x in v]
            if o.watch:
                now = fine.u[0][fine.live]
                row.append(float(abs(now - before).max()) / o.lam)
                before = now
            rows.append((run.t, *row))
            write_csv(o, rows)
            print(f"{run.t:8.3f} {rows[-1][1]:.10f}", flush=True)
            if not np.isfinite(v[0]) or abs(v[0]) > 1e6 * o.lam:
                write_atomic(o.out + ".done", f"blew up at {run.t:g} M\n")
                print("# the field blew up; stopped")
                return
        if o.stop_at is not None and run.t >= o.stop_at - 1e-9:
            save()
            print(f"# stopped at {run.t:g} M as asked")
            return
        if time.monotonic() - saved > 60 * o.save_minutes:
            save()
            saved = time.monotonic()
    if run.steps > first:
        sec = time.monotonic() - began
        print(f"# {sec:.1f} s after the first step, {sec / ((run.steps - first) * dt):.3f} s per M, "
              f"{o.threads} threads")
    write_atomic(o.out + ".done", f"finished at {run.t:g} M\n")
    if os.path.exists(state):
        os.remove(state)


if __name__ == "__main__":
    main(ARGS)
