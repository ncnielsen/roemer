"""The program's own tests.  Criteria stand in README.md and were set before the runs.

    python3 tests.py THREADS NAME...     names: 1 2 3 4 5 6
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


def test1():
    a = 0.6
    kf, kp = np.array([1.1, -0.7, 0.9]), np.array([-0.6, 1.2, 0.8])
    for mode in ("exact", "fd"):
        errs = []
        for n, h in ((33, 0.1), (65, 0.05), (129, 0.025)):
            xs = (np.arange(n) - n // 2) * h
            X, Y, Z = np.meshgrid(xs, xs, xs, indexing="ij")
            u = np.stack([np.sin(kf[0]*X + kf[1]*Y + kf[2]*Z + 0.3),
                          np.cos(kp[0]*X + kp[1]*Y + kp[2]*Z - 0.4)])
            C = np.zeros((field.NF, n, n, n))
            damp = np.zeros((1, 1, 1))
            field.coefficients(xs, h, a, 1.0, 0.0, 1.3, 1.7, True, 0.0, mode == "fd", False,
                               C, damp)
            K = np.zeros_like(u)
            field.rates(u, C, damp, h, 0.5, True, False, K)
            s = (n - 1) // 32
            sel = slice(3 * s, n - 3 * s, s)
            x, y, z = (v[sel, sel, sel].ravel() for v in (X, Y, Z))
            keep = x*x + y*y + z*z >= 1.05**2
            x, y, z = x[keep], y[keep], z[keep]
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
            err = K[1][sel, sel, sel].ravel()[keep] + rest / g[0, 0]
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


for name in sys.argv[2:]:
    t = time.time()
    globals()["test" + name]()
    print(f"  ({time.time() - t:.0f} s)", flush=True)
