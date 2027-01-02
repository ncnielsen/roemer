"""The program's own tests.  Criteria stand in README.md and were set before the runs.

    python3 tests.py THREADS NAME...     names: 1 2 3 4 5 6 8 9 10 11
"""
import os
import subprocess
import sys
import tempfile
import time

THREADS = sys.argv[1]
os.environ["NUMBA_NUM_THREADS"] = THREADS
import numpy as np
import exact
import field

HERE = os.path.dirname(os.path.abspath(__file__))


def verdict(name, ok, text):
    print(f"test {name}: {'passed' if ok else 'FAILED'}: {text}", flush=True)


# ---- 1: the remainder of a smooth function
def inverse_metric(x, y, z, a):
    r2 = x * x + y * y + z * z - a * a
    r = np.sqrt(0.5 * (r2 + np.sqrt(r2**2 + 4 * a * a * z * z)))
    l = np.stack([np.ones_like(x), (r*x + a*y) / (r*r + a*a), (r*y - a*x) / (r*r + a*a), z / r])
    H = r**3 / (r**4 + a * a * z * z)
    eta = np.diag([-1.0, 1, 1, 1])
    g = eta[:, :, None] + 2 * H * l[:, None] * l[None]
    return np.moveaxis(np.linalg.inv(np.moveaxis(g, -1, 0)), 0, -1)


KF, KP = np.array([1.1, -0.7, 0.9]), np.array([-0.6, 1.2, 0.8])


def waves(xs):
    X, Y, Z = np.meshgrid(xs, xs, xs, indexing="ij")
    return np.stack([np.sin(KF[0]*X + KF[1]*Y + KF[2]*Z + 0.3),
                     np.cos(KP[0]*X + KP[1]*Y + KP[2]*Z - 0.4)])


def exact_rate(x, y, z, a):
    """dp/dt for the plane waves, from a metric inverted numerically."""
    kf, kp = KF, KP
    g = inverse_metric(x, y, z, a)
    div = np.zeros((4, x.size))
    e = 2e-3
    for d in range(3):      # sixth-order differences with a small step of their own
        for m, c in ((1, 3 / 4), (2, -3 / 20), (3, 1 / 60)):
            o = [m * e * (d == q) for q in range(3)]
            div += c / e * (inverse_metric(x + o[0], y + o[1], z + o[2], a)[d + 1]
                            - inverse_metric(x - o[0], y - o[1], z - o[2], a)[d + 1])
    pf = kf[0]*x + kf[1]*y + kf[2]*z + 0.3
    pp = kp[0]*x + kp[1]*y + kp[2]*z - 0.4
    rest = div[0] * np.cos(pp)
    for i in range(3):
        rest += div[i+1] * kf[i] * np.cos(pf) - 2 * g[0, i+1] * kp[i] * np.sin(pp)
        for j in range(3):
            rest -= g[i+1, j+1] * kf[i] * kf[j] * np.sin(pf)
    return -rest / g[0, 0]


def test1():
    a = 0.6
    for mode in ("exact", "fd"):
        errs = []
        for n, h in ((33, 0.1), (65, 0.05), (129, 0.025)):
            xs = (np.arange(n) - n // 2) * h
            X, Y, Z = np.meshgrid(xs, xs, xs, indexing="ij")
            u = waves(xs)
            C = np.zeros((field.NF, n, n, n))
            damp = np.zeros((1, 1, 1))
            field.coefficients(xs, h, a, 1.0, 0.0, 1.3, 1.7, True, 0.0, mode == "fd", False,
                               C, damp)
            K = np.zeros_like(u)
            field.rates(u, C, damp, h, np.full((n, n, n), 0.5), True, False, K)
            s = (n - 1) // 32
            sel = slice(3 * s, n - 3 * s, s)
            x, y, z = (v[sel, sel, sel].ravel() for v in (X, Y, Z))
            keep = x*x + y*y + z*z >= 1.05**2
            x, y, z = x[keep], y[keep], z[keep]
            err = K[1][sel, sel, sel].ravel()[keep] - exact_rate(x, y, z, a)
            errs.append((np.sqrt(np.mean(err**2)), abs(err).max()))
        errs = np.array(errs)
        o = np.log2(errs[:-1] / errs[1:])
        verdict("1 (Gamma " + mode + ")", 3.7 <= o[1, 0] <= 4.3,
                f"rms {errs[:, 0]}, order {o[:, 0]}; largest {errs[:, 1]}, order {o[:, 1]}")


# ---- 2: a wave packet through the edges, flat space
def packet(run, t):
    g = lambda s: s * np.exp(-s * s / 4)
    dg = lambda s: (1 - s * s / 2) * np.exp(-s * s / 4)
    out = []
    for b in run.boxes:
        X, Y, Z = np.meshgrid(b.xs - 0.5, b.xs - 0.3, b.xs + 0.2, indexing="ij")
        r = np.maximum(np.sqrt(X*X + Y*Y + Z*Z), 1e-3)
        out.append(np.stack([(g(r + t) + g(r - t)) / (2 * r), (dg(r + t) - dg(r - t)) / (2 * r)]))
    return out


def test2():
    hs, errs = [], []
    for n in (33, 49, 65, 81):
        h = 6.4 / (n - 1)
        o = field.parser().parse_args(["--N", str(n), "--a", "0", "--boxes", "3"])
        run = field.Run(o, h, mass=0.0, log=lambda s: None)
        for b, v in zip(run.boxes, packet(run, 0.0)):
            b.u[:] = v
        for _ in range(round(6.0 / (run.boxes[0].h / 4))):
            run.advance()
        sq, vol = np.zeros(2), 0.0
        for lev, (b, v) in enumerate(zip(run.boxes, packet(run, run.t))):
            X, Y, Z = np.meshgrid(b.xs, b.xs, b.xs, indexing="ij")
            keep = X*X + Y*Y + Z*Z < 81
            if lev < 2:             # leave out what a finer box covers
                keep &= np.maximum(np.maximum(abs(X), abs(Y)), abs(Z)) > 3.2 * 2**(1 - lev) + 1e-9
            sq += [np.sum((b.u[q] - v[q])[keep]**2) * b.h**3 for q in range(2)]
            vol += keep.sum() * b.h**3
        hs.append(h)
        errs.append(np.sqrt(sq / vol))
        print(f"  N={n} t={run.t:g} rms error phi {errs[-1][0]:.4e} p {errs[-1][1]:.4e}", flush=True)
    errs, hs = np.array(errs), np.array(hs)
    o = np.log(errs[:-1] / errs[1:]) / np.log(hs[:-1] / hs[1:])[:, None]
    verdict("2", (o[1:] >= 3.0).all(), f"orders phi {o[:, 0]}, p {o[:, 1]}")


# ---- 3: no spin, everything smooth
def test3():
    with tempfile.TemporaryDirectory() as d:
        f = os.path.join(d, "t3.csv")
        subprocess.run([sys.executable, os.path.join(HERE, "field.py"), "--threads", THREADS,
                        "--a", "0", "--N", "57", "--h", "0.1", "--inside", "fill",
                        "--gamma", "exact", "--tend", "60.8", "--out", f], check=True)
        d = np.loadtxt(f, delimiter=",", skiprows=2)
    diff = 100 * (d[-1, 1] / (11 / 6) - 1)
    verdict("3", abs(diff) <= 0.3, f"average {d[-1, 1]:.7f} at {d[-1, 0]:g} M, exact 11/6, {diff:+.4f} %")


# ---- 4: the exact average
def test4():
    for a in (0.0, 0.5, 0.6):
        q, m = exact.quadrature(a), exact.modes(a)[0]
        other = [exact.quadrature(a, 50, 40), exact.modes(a, 36, 12, 40)[0]]
        spread = max(abs(q - v) for v in [m] + other)
        ok = spread < 1e-10 and (a > 0 or abs(q - 11 / 6) < 1e-12)
        verdict(f"4 (spin {a:g})", ok, f"{q:.14f}, modes {m:.14f}, largest spread {spread:.1e}")


SMALL = ["--N", "45", "--h", "0.15", "--tend", "4.8", "--every", "1.2"]


def table(extra, f, threads=THREADS):
    env = dict(os.environ, NUMBA_NUM_THREADS=str(threads))
    subprocess.run([sys.executable, os.path.join(HERE, "field.py"), *SMALL, *extra,
                    "--threads", str(threads), "--out", f], check=True, env=env,
                   stdout=subprocess.DEVNULL)
    return open(f).read()


# ---- 5: the same numbers for one thread and for THREADS threads
def test5():
    if int(THREADS) < 2:
        print("test 5: not run, it needs two threads or more")
        return
    with tempfile.TemporaryDirectory() as d:
        one, many = table([], d + "/one.csv", 1), table([], d + "/many.csv")
    verdict("5", one == many, f"1 and {THREADS} threads, tables compared byte by byte")


# ---- 6: a run that was stopped and resumed
def test6():
    with tempfile.TemporaryDirectory() as d:
        whole = table([], d + "/whole.csv")
        table(["--stop-at", "2.4"], d + "/parts.csv")
        parts = table([], d + "/parts.csv")
    verdict("6", whole == parts, "stopped at 2.4 M and resumed, tables compared byte by byte")


# ---- 8: mixed differences beside the cut-out
def test8():
    a, rc = 0.6, 1.05
    for mode in ("exact", "fd"):
        errs, count = [], []
        for n, h in ((49, 0.1), (97, 0.05), (193, 0.025)):
            xs = (np.arange(n) - n // 2) * h
            live, cut, pairs, beside, info = field.cut_out(xs, a, rc, "A", "own_stencils")
            kind = field.own_stencils(live, beside)
            u = waves(xs)
            u[:, ~live] = np.nan
            C = np.zeros((field.NF, n, n, n))
            field.coefficients(xs, h, a, 1.0, 0.0, 1.3, 1.7, True, 0.0, mode == "fd", False,
                               C, np.zeros((1, 1, 1)))
            K = np.zeros_like(u)
            field.rates(u, C, np.zeros((1, 1, 1)), h, np.full((n, n, n), 0.5), True, False, K)
            field.rates_beside(u, C, h, np.full((n, n, n), 0.5), True, beside, kind, K)
            i, j, k = beside.T
            err = K[1][i, j, k] - exact_rate(xs[i], xs[j], xs[k], a)
            errs.append((np.sqrt(np.mean(err**2)), abs(err).max()))
            count.append(len(beside))
        errs = np.array(errs)
        o = np.log2(errs[:-1] / errs[1:])
        whole = np.log2(errs[0] / errs[2]) / 2
        verdict("8a (Gamma " + mode + ")", bool((whole >= 3.0).all()),
                f"{count} points; rms {errs[:, 0]}, order {o[:, 0]}, whole {whole[0]:.3f}; "
                f"largest {errs[:, 1]}, order {o[:, 1]}, whole {whole[1]:.3f}")
    for extra in ([], ["--direction", "B"], ["--aside", "0.5"]):
        o = field.parser().parse_args(extra)
        result = []
        for poison in (False, True):
            run = field.Run(o, 0.1, log=lambda s: None)
            hor = field.Horizon(run)
            if poison:
                for b in run.boxes:
                    b.u[:, ~b.live] = np.nan
            run.advance()
            run.advance()
            result.append([hor.average(run.boxes[-1].u[0])]
                          + [b.u[:, b.live] for b in run.boxes])
        same = result[0][0] == result[1][0] and all(
            np.array_equal(p, q) for p, q in zip(result[0][1:], result[1][1:]))
        verdict("8b " + " ".join(extra), same and np.isfinite(result[1][0]).all(),
                f"to {run.t:g} M with zeros and with NaN in the cut-out, "
                "all evolved points compared bit by bit")


# ---- 9: both rates of form q
def test9():
    a, rc = 0.6, 1.05
    for up in (False, True):
        every, near = [], []
        for n, h in ((49, 0.1), (97, 0.05), (193, 0.025)):
            xs = (np.arange(n) - n // 2) * h
            live, cut, pairs, beside, info = field.cut_out(xs, a, rc, "A", "own_stencils")
            kind = field.own_stencils(live, beside)
            X, Y, Z = np.meshgrid(xs, xs, xs, indexing="ij")
            C = np.zeros((field.NF, n, n, n))
            field.coefficients(xs, h, a, 1.0, 0.0, 1.3, 1.7, True, 0.0, False, False, C,
                               np.zeros((1, 1, 1)))
            u = waves(xs)
            speed = C[0] * C[1] * (C[2] * KF[0] + C[3] * KF[1] + C[4] * KF[2])
            u[1] -= speed * np.cos(KF[0]*X + KF[1]*Y + KF[2]*Z + 0.3)
            u[:, ~live] = np.nan
            K = np.zeros_like(u)
            half = np.full((n, n, n), 0.5)
            field.rates_q(u, C, np.zeros((1, 1, 1)), h, half, up, False, K)
            field.rates_beside_q(u, C, h, half, up, beside, kind, K)
            s = (n - 1) // 48
            grid = np.zeros(live.shape, bool)       # the points of the first spacing
            grid[3*s:n-3*s:s, 3*s:n-3*s:s, 3*s:n-3*s:s] = True
            grid &= X*X + Y*Y + Z*Z >= 1.4**2
            for pts, out in ((np.argwhere(grid), every), (beside, near)):
                i, j, k = pts.T
                x, y, z = xs[i], xs[j], xs[k]
                pp = KP[0]*x + KP[1]*y + KP[2]*z - 0.4
                slope = -(C[0] * C[1] * (C[2] * KP[0] + C[3] * KP[1] + C[4] * KP[2]))[i, j, k] \
                    * np.sin(pp)
                e0 = K[0][i, j, k] - np.cos(pp)
                e1 = K[1][i, j, k] - (exact_rate(x, y, z, a) - slope)
                out.append([np.sqrt(np.mean(e0**2)), np.sqrt(np.mean(e1**2))])
        every, near = np.array(every), np.array(near)
        oe, on = np.log2(every[:-1] / every[1:]), np.log2(near[0] / near[2]) / 2
        verdict("9 " + ("lopsided" if up else "centred"),
                bool((abs(oe[1] - 4) <= 0.3).all() and (on >= 3).all()),
                f"rms of both rates {every.tolist()}, orders {oe.tolist()}; "
                f"beside the cut-out {near.tolist()}, whole orders {on.tolist()}")


# ---- 10: short runs without spin against the radial equation
def test10(names=("U", "K1", "K2")):
    import radial
    ref = np.interp(40.0, *radial.radial(0.05, tend=40.0).T)
    extra = {"U": [], "K1": ["--form", "q", "--advection", "lopsided"]}
    extra["K2"] = extra["K1"] + ["--window", "off"]
    for name in names:
        with tempfile.TemporaryDirectory() as d:
            f = os.path.join(d, "t.csv")
            subprocess.run([sys.executable, os.path.join(HERE, "field.py"), "--threads", THREADS,
                            "--a", "0", "--N", "57", "--h", "0.1", "--tend", "40", "--out", f,
                            *extra[name]], check=True, stdout=subprocess.DEVNULL)
            v = np.loadtxt(f, delimiter=",", skiprows=2)[-1, 1]
        diff = 100 * (v / ref - 1)
        verdict("10 " + name, abs(diff) <= 0.3, f"{v:.7f} at 40 M, radial {ref:.7f}, {diff:+.3f} %")


# ---- 11: the exact settled field as a start
def test11():
    a = 0.6
    s = exact.Settled(a)
    c, w = np.polynomial.legendre.leggauss(40)
    f = s(np.full(40, exact.horizon(a)), c)[0]
    off = abs(0.5 * np.sum(w * f) - exact.quadrature(a))
    verdict("11a", off < 1e-9, f"average on the horizon differs from the quadrature by {off:.1e}")
    errs = []
    for n, h in ((49, 0.1), (97, 0.05), (193, 0.025)):
        o = field.parser().parse_args(["--N", str(n), "--a", str(a), "--boxes", "1", "--form", "q",
                                       "--advection", "lopsided", "--window", "off",
                                       "--gamma", "exact", "--start", "settled", "--lam", "1"])
        run = field.Run(o, h, log=lambda t: None)
        field.settled_start(run)
        b = run.boxes[0]
        run.rate(0, b.u, b.K)
        m = (n - 1) // 48
        X, Y, Z = np.meshgrid(b.xs, b.xs, b.xs, indexing="ij")
        keep = np.zeros(b.live.shape, bool)
        keep[3*m:n-3*m:m, 3*m:n-3*m:m, 3*m:n-3*m:m] = True
        keep &= X*X + Y*Y + Z*Z >= 1.4**2
        errs.append([np.sqrt(np.mean(b.K[q][keep]**2)) for q in range(2)])
    errs = np.array(errs)
    o = np.log2(errs[:-1] / errs[1:])
    verdict("11b", bool((abs(o[1] - 4) <= 0.3).all()),
            f"rms rates of the settled field {errs.tolist()}, orders {o.tolist()}")


for name in sys.argv[2:]:
    t = time.time()
    globals()["test" + name]()
    print(f"  ({time.time() - t:.0f} s)", flush=True)
