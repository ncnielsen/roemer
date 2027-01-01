"""Test F0c of docs/plan_shells_s3_motion.md: shell and box joined, in one dimension, along the line of motion, in front of the moving hole and behind it.
The true shift b(R), light speed l(R) and grid speed c of `shell_s3_1d_motion.speeds`; lower-order terms left out. Shell: inner edge with three extrapolated ghosts,
spacing h, moving; box: lattice at rest, spacing h in the box's frame, from the cut to `far` beyond it, zero there. Ghosts of each from the other by six-point interpolation
at every Runge-Kutta stage, the division into evolved points and ghosts made anew after every step, released points started from the shell: as in the program.
The hole crosses whole cells in one period, so the growth per step is that of the period map (largest eigenvalue). W1: (u, q) with the shift term on both grids;
W2: (u, p = q - b u_x) on both. Run: python3 tools/shell_s3_1d_joined.py"""
import numpy as np
from shell_s3_1d_motion import speeds

D1 = np.array([0, 1, -8, 0, 8, -1, 0]) / 12
D2 = np.array([0, -1, 16, -30, 16, -1, 0]) / 12
D6 = np.array([1, -6, 15, -20, 15, -6, 1.0])
EXT = np.array([5, -10, 10, -5, 1.0])


def lag6(t):
    return np.array([np.prod([(t - j) / (i - j) for j in range(6) if j != i]) for i in range(6)])


def conv(u, c):
    """Differences of an array with three ghosts on each side."""
    return sum(w * u[i:len(u) - 6 + i] for i, w in enumerate(c) if w)


def growth(m, hole, r_in, cut, v, behind, variant, sig=0.3, far=2.0):
    g, h, w = 1 / np.sqrt(1 - v * v), 1 / m, -v if behind else v
    n = np.array([-1.0 if behind else 1.0, 0, 0])
    k = int(1.25 * m) + 1
    R = r_in + np.arange(k) * h
    sb, sl, sc = speeds(R, n, v, hole)
    sb, sl = sb[:, None], sl[:, None]
    steps, cells = (1, 0) if v == 0 else {0.5: (8, 1), 0.3: (40, 3), 0.1: (40, 1)}[round(v, 3)]
    dt = 0.25 * h
    # the lattice X_j = j h in the box's frame, distance from the hole (X - w t); enough points at both ends for the drift
    j0 = int(np.ceil(cut / g / h - 1e-9)) - cells - 4
    L = int(far / g * m) + 2 * cells + 12
    X = (j0 + np.arange(L)) * h
    first = lambda t: int(np.argmax(g * (X - w * t) >= cut - 1e-9))
    f0, count = first(0.0), int(far / g * m)
    ns = 2 * (k + count)
    Y = np.eye(ns).reshape(2, k + count, ns)
    su, cu = np.zeros((2, k + 6, ns)), np.zeros((2, L + 6, ns))
    su[:, 3:k + 3] = Y[:, :k]
    cu[:, 3 + f0:3 + f0 + count] = Y[:, k:]
    last = f0 + count  # the far end stands still for the period

    def prepare(su, cu, t, f):
        for j in range(f - 3, f):  # box ghosts from evolved shell points
            x = (g * (X[j] - w * t) - r_in) / h
            b = int(np.clip(np.floor(x) - 2, 0, k - 6))
            cu[:, 3 + j] = np.einsum("i,ci...->c...", lag6(x - b), su[:, 3 + b:9 + b])
        for i in range(k, k + 3):  # shell ghosts from evolved box points
            x = ((r_in + i * h) / g + w * t) / h - j0
            b = int(np.floor(x) - 2)
            assert b >= f, "reads a ghost"
            su[:, 3 + i] = np.einsum("i,ci...->c...", lag6(x - b), cu[:, 3 + b:9 + b])
        for i in (2, 1, 0):
            su[:, i] = np.einsum("i,ci...->c...", EXT, su[:, i + 1:i + 6])

    def rate(u, b, l, c, d):
        (a, q), o = u, np.zeros((2, u.shape[1] - 6, u.shape[2]))
        ko = sig / (64 * h)
        if variant == "W1":
            o[0] = q[3:-3] + c * conv(a, D1) / d
            o[1] = (l * l - b * b) * conv(a, D2) / d ** 2 + b * b * conv(a, D6) / (12 * d * d) + (2 * b + c) * conv(q, D1) / d
        else:
            o[0] = q[3:-3] + (b + c) * conv(a, D1) / d
            o[1] = l * l * conv(a, D2) / d ** 2 + (b + c) * conv(q, D1) / d
        return o + ko * np.stack([conv(a, D6), conv(q, D6)])

    t, f = 0.0, f0
    prepare(su, cu, t, f)
    for _ in range(steps):
        ys, yc, s0, c0 = su.copy(), cu.copy(), su.copy(), cu.copy()
        for st, (wt, nx) in enumerate([(1 / 6, 0.5), (1 / 3, 0.5), (1 / 3, 1.0), (1 / 6, 0.0)]):
            ts = t + [0, 0.5, 0.5, 1][st] * dt
            if st:
                prepare(ys, yc, ts, f)
            ks = rate(ys, sb, sl, sc, h)
            x = g * (X[f:last] - w * ts)
            cb, cl, _ = speeds(x, n, v, hole)
            kc = rate(yc[:, f:last + 6], (cb / g)[:, None], (cl / g)[:, None], 0.0, h)
            su[:, 3:k + 3] += dt * wt * ks
            ys[:, 3:k + 3] = s0[:, 3:k + 3] + nx * dt * ks
            cu[:, 3 + f:3 + last] += dt * wt * kc
            yc[:, 3 + f:3 + last] = c0[:, 3 + f:3 + last] + nx * dt * kc
        t += dt
        prepare(su, cu, t, f)
        f = first(t)
        cu[:, 3 + last:] = 0
        prepare(su, cu, t, f)
    # one period later the picture is the same, `cells` further on
    s = f - f0
    assert abs(s) == cells or cells == 0
    out = np.concatenate([su[:, 3:k + 3], np.stack([cu[c, 3 + f:3 + f + count] for c in (0, 1)])], axis=1)
    return float(np.abs(np.linalg.eigvals(out.reshape(ns, ns))).max() ** (1 / steps))


if __name__ == "__main__":
    print("| hole | v | grid | W1 in front | W1 behind | W2 in front | W2 behind |\n|---|---|---|---|---|---|---|")
    for name, hole, r_in, cut in (("K, spin 0.7", 0.7, 1.3, 2.0), ("H", "H", 0.6, 1.3)):
        for v in (0.0, 0.1, 0.3, 0.5):
            for m in (12, 16, 24):
                print(f"| {name} | {v} | M/{m} | " + " | ".join(f"{growth(m, hole, r_in, cut, v, b, var):.6f}" for var in ("W1", "W2") for b in (False, True)) + " |", flush=True)
