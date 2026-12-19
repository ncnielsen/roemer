"""Stage 1, items 1 and 2: the outflow set of M1 (plan, Sec. 3) on Cartesian grids.

An evolved point p may lack neighbours in direction s along axis a (some p + k s e_a, k = 1..K, excised) only if
    s (lambda_pm - xdot_b^a) >= mu alpha sqrt(gamma^aa)   for both lambda_pm = -beta^a pm alpha sqrt(gamma^aa)
("surface" frame, the plan's rule). Variant "both": additionally s lambda_pm >= mu alpha sqrt(gamma^aa) (grid frame;
see the 1D analysis, energy.py). E is the largest set inside r_rest < r_+ with that property; it is found by
removing offending excised points until nothing changes (the property is closed under unions, so this gives the
largest such set).

Usage: python3 mask.py single [a:h ...]  -> results/stage1/mask_single.csv (or mask_single_part.csv for a subset)
       python3 mask.py binary            -> results/stage1/mask_binary.csv
       python3 mask.py kerr              -> results/stage1/kerr_threshold.txt
"""
import itertools
import os
import sys

import numpy as np

import ks

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", "stage1")


def shift(arr, d, axis):
    """out[i] = arr[i + d] along axis, False outside."""
    out = np.zeros_like(arr)
    n = arr.shape[axis]
    src = [slice(None)] * 3
    dst = [slice(None)] * 3
    if d > 0:
        src[axis] = slice(d, n)
        dst[axis] = slice(0, n - d)
    else:
        src[axis] = slice(0, n + d)
        dst[axis] = slice(-d, n)
    out[tuple(dst)] = arr[tuple(src)]
    return out


def outflow_set(E0, good, K):
    """good[(a, s)]: boolean array, true where the point may have excised neighbours on side s of axis a."""
    E = E0.copy()
    while True:
        bad = np.zeros_like(E)
        for (a, s), G in good.items():
            viol = ~E & ~G  # evolved points that may not border E on side s
            for k in range(1, K + 1):
                # q = p + k s e_a is bad if q is excised and p violates
                bad |= E & shift(viol, -k * s, a)
        if not bad.any():
            return E
        E &= ~bad


def good_sets(alpha, beta, gup, xdot, mu, frame):
    good = {}
    for a in range(3):
        cs = alpha * np.sqrt(gup[a, a])
        lam = (-beta[a] - cs, -beta[a] + cs)
        for s in (1, -1):
            ok = np.ones(alpha.shape, bool)
            for l in lam:
                ok &= s * (l - xdot[a]) >= mu * cs
                if frame == "both":
                    ok &= s * l >= mu * cs
            good[(a, s)] = ok
    return good


def measure(E, X, centre, vdir):
    """Extents of E about the centre: trailing (along -vdir), leading (+vdir), perpendicular; longest runs of excised
    points along each axis (chord_min: the smallest of the three axes' longest runs)."""
    if not E.any():
        return dict(n=0, r_trail=0.0, r_lead=0.0, r_perp=0.0, chord_min=0, chord_motion=0)
    pts = np.stack([X[i][E] - centre[i] for i in range(3)], axis=1)
    proj = pts @ vdir
    perp = np.linalg.norm(pts - np.outer(proj, vdir), axis=1)
    chords = []
    for a in range(3):
        Ea = np.moveaxis(E, a, -1).astype(np.int32)
        run = np.zeros(Ea.shape[:-1], np.int32)
        best = np.zeros(Ea.shape[:-1], np.int32)
        for i in range(Ea.shape[-1]):
            run = (run + 1) * Ea[..., i]
            best = np.maximum(best, run)
        chords.append(int(best.max()))
    am = int(np.argmax(np.abs(vdir)))
    return dict(n=int(E.sum()), r_trail=float(max(0.0, -proj.min())), r_lead=float(max(0.0, proj.max())),
                r_perp=float(perp.max()), chord_min=min(chords), chord_motion=chords[am])


def grid(centre, half, h, off):
    n = int(np.ceil(half / h))
    ax = [centre[i] + (np.arange(-n, n + 1) + off[i]) * h for i in range(3)]
    return np.meshgrid(*ax, indexing="ij")


OFFSETS = list(itertools.product((0.0, 0.25, 0.5), repeat=3))


def summarise(ms):
    return dict(n_min=min(m["n"] for m in ms), empty_any=any(m["n"] == 0 for m in ms),
                r_trail_min=min(m["r_trail"] for m in ms), r_lead_min=min(m["r_lead"] for m in ms),
                r_perp_min=min(m["r_perp"] for m in ms), chord_min=min(m["chord_min"] for m in ms),
                chord_motion_min=min(m["chord_motion"] for m in ms))


def run_single(only=None):
    """only: optional (a, h) pairs to compute. At h = M/40 two grid offsets and K = 2 only (cost)."""
    rows = []
    M = 1.0
    for a_spin in (0.0, 0.7):
        rp = ks.r_plus(M, a_spin)
        for h in (0.1, 0.05, 0.025):
            if only and (a_spin, h) not in only:
                continue
            offs = OFFSETS if h > 0.03 else [(0.0, 0.0, 0.0), (0.5, 0.5, 0.5)]
            Ks = (2, 3) if h > 0.03 else (2,)
            for v in (0.0, 0.1, 0.3, 0.5):
                vel = np.array([v, 0.0, 0.0])
                vdir = np.array([1.0, 0.0, 0.0])
                res = {}
                for off in offs:
                    X = grid(np.zeros(3), rp + 4 * h, h, off)
                    al, be, gu, r = ks.single_hole_adm(*X, M, a_spin, vel, np.zeros(3))
                    E0 = r < rp
                    for frame in ("surface", "both"):
                        for mu in (0.0, 0.1, 0.25, 0.5):
                            g = good_sets(al, be, gu, vel, mu, frame)
                            for K in Ks:
                                E = outflow_set(E0, g, K)
                                res.setdefault((frame, mu, K), []).append(measure(E, X, np.zeros(3), vdir))
                for (frame, mu, K), ms in res.items():
                    row = dict(a=a_spin, h=h, v=v, frame=frame, mu=mu, K=K, **summarise(ms))
                    rows.append(row)
                    print(row, flush=True)
    write(rows, "mask_single.csv" if not only else "mask_single_part.csv")


def run_binary():
    """Superposed boosted Schwarzschild holes (M = 1 each) at x = +-d/2, velocities +-v along y. d = 10M at the plan's
    v = 0.2 and at the Newtonian v = sqrt(2M/d)/2, then smaller separations of a prescribed "kinematic merger" with
    the Newtonian speed. Points where the superposed metric is not Lorentzian with a spacelike slice ("invalid") must
    be excised; they are allowed to border E, and the number the mask leaves outside E is recorded.
    Extents are measured along the grid lines through the grid point nearest the centre of the hole at +x: trailing
    (-y), leading (+y), outward (+x) and inward (-x, towards the companion), counting contiguous excised points."""
    rows = []
    M, rp = 1.0, 2.0
    cases = [(10.0, 0.2)] + [(d, 0.5 * np.sqrt(2.0 / d)) for d in (10.0, 6.0, 4.0)]
    for d, v in cases:
        c1, c2 = np.array([d / 2, 0, 0]), np.array([-d / 2, 0, 0])
        holes = [(M, 0.0, np.array([0, v, 0]), c1), (M, 0.0, np.array([0, -v, 0]), c2)]
        for h in (0.1, 0.05, 0.025):
            res = {}
            offs = [(0.0, 0.0, 0.0), (0.5, 0.5, 0.5)] if h > 0.03 else [(0.0, 0.0, 0.0)]
            for off in offs:
                n_x = int(np.ceil((d / 2 + rp + 4 * h) / h))
                n_y = int(np.ceil((rp + 4 * h) / h))
                ax = (np.arange(-n_x, n_x + 1) + off[0]) * h
                ay = (np.arange(-n_y, n_y + 1) + off[1]) * h
                az = (np.arange(-n_y, n_y + 1) + off[2]) * h
                X = np.meshgrid(ax, ay, az, indexing="ij")
                shape = X[0].shape
                al = np.empty(shape)
                be = np.empty((3,) + shape)
                gu = np.empty((3, 3) + shape)
                r1 = np.empty(shape)
                r2 = np.empty(shape)
                valid = np.empty(shape, bool)
                for i in range(shape[0]):
                    a_, b_, g_, rr, ok = ks.superposed_adm(X[0][i], X[1][i], X[2][i], holes)
                    al[i], be[:, i], gu[:, :, i] = a_, b_, g_
                    r1[i], r2[i] = rr
                    valid[i] = ok
                vel = np.stack([np.zeros(shape), np.where(r1 < r2, v, -v), np.zeros(shape)])
                E0 = (r1 < rp) | (r2 < rp)
                ix0 = int(np.argmin(np.abs(ax - c1[0])))
                iy0 = int(np.argmin(np.abs(ay)))
                iz0 = int(np.argmin(np.abs(az)))
                half = ax[:ix0 + 1] > 0  # the inner axis on this hole's side of the midplane
                inv_line = (~valid[:ix0 + 1, iy0, iz0] & half)[::-1]
                r_inv_in = float(np.max(np.nonzero(inv_line)[0]) * h) if inv_line.any() else 0.0
                for frame in ("surface", "both"):
                    for mu in (0.0, 0.1, 0.25):
                        g = good_sets(al, be, gu, vel, mu, frame)
                        for k in g:
                            g[k] |= ~valid
                        E = outflow_set(E0, g, 2)

                        def run(line):
                            n = 0
                            for q in line:
                                if not q:
                                    break
                                n += 1
                            return n

                        m = dict(trail=run(E[ix0, iy0::-1, iz0]) * h, lead=run(E[ix0, iy0:, iz0]) * h,
                                 out=run(E[ix0:, iy0, iz0]) * h, inward=run(E[ix0::-1, iy0, iz0]) * h,
                                 bad=int((~valid & ~E).sum()), n=int(E.sum()))
                        res.setdefault((frame, mu), []).append(m)
            for (frame, mu), ms in res.items():
                row = dict(d=d, v=round(float(v), 4), h=h, frame=frame, mu=mu,
                           r_trail_min=min(m["trail"] for m in ms), r_lead_min=min(m["lead"] for m in ms),
                           r_out_min=min(m["out"] for m in ms), r_in_min=min(m["inward"] for m in ms),
                           invalid_on_inner_axis_to=r_inv_in, invalid_left_max=max(m["bad"] for m in ms),
                           n_min=min(m["n"] for m in ms))
                rows.append(row)
                print(row, flush=True)
    write(rows, "mask_binary.csv")


def run_kerr_threshold():
    """Kerr at rest: the size of the outflow set (smallest over three grid offsets) against the spin, K = 1 and 2."""
    lines = []
    for a in (0.1, 0.125, 0.15, 0.175, 0.2, 0.7):
        rp = ks.r_plus(1.0, a)
        out = []
        for h in (0.1, 0.05):
            for K in (1, 2):
                res = []
                for off in [(0, 0, 0), (0.5, 0.5, 0.5), (0.25, 0.25, 0.5)]:
                    X = grid(np.zeros(3), rp + 0.4, h, off)
                    al, be, gu, r = ks.single_hole_adm(*X, 1.0, a, np.zeros(3), np.zeros(3))
                    E = outflow_set(r < rp, good_sets(al, be, gu, np.zeros(3), 0.0, "surface"), K)
                    res.append(int(E.sum()))
                out.append((h, K, min(res)))
        lines.append(f"a {a} {out}")
        print(lines[-1], flush=True)
    with open(os.path.join(OUT, "kerr_threshold.txt"), "w") as f:
        f.write("# spin a/M: (h/M, K, number of points in the outflow set, smallest over 3 offsets); v = 0, mu = 0\n")
        f.write("\n".join(lines) + "\n")


def write(rows, name):
    os.makedirs(OUT, exist_ok=True)
    keys = list(rows[0].keys())
    with open(os.path.join(OUT, name), "w") as f:
        f.write(",".join(keys) + "\n")
        for r in rows:
            f.write(",".join(f"{r[k]:.4g}" if isinstance(r[k], float) else str(r[k]) for k in keys) + "\n")


if __name__ == "__main__":
    if sys.argv[1] == "single":
        run_single([tuple(map(float, x.split(":"))) for x in sys.argv[2:]] or None)
    elif sys.argv[1] == "kerr":
        run_kerr_threshold()
    else:
        run_binary()
