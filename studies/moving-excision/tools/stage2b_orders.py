"""Stage 2b analysis: stability and convergence orders of E1c and E4 on the grids M/12, M/16, M/24.

python3 tools/stage2b_orders.py            -> prints the tables (markdown) and writes the plots into results/stage2b/

Runs (results/stage2b): runs_stationary/ (the stationary field alone, exact reference at every time; M/12 and M/16 to
200M, M/24 to 50M) and runs/ (the shell, to 50M on all grids). E1c's stationary M/12 runs are stage 2a's
(results/stage2a/runs_stationary, the same set-up; only the snapshot points differ, which the stationary measures do not
use).

Measures (as stage 2a): stability, finite to the end and the energy-like error norm and max |e_psi| outside the
horizon at the end no larger than twice their values at half the end time; the L2 error outside 2.5M (and outside
the sponge) and sqrt(E) of the energy-like norm against the exact field, orders per pair and the least-squares slope
over the three grids; the three-grid self-convergence of the shell runs on the shared points (multiples of M/4) at
50M: Q = |u12 - u16| / |u16 - u24|, p from (h1^p - h2^p)/(h2^p - h3^p) = Q.
"""
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
R = os.path.join(HERE, "..", "results", "stage2b")
R2A = os.path.join(HERE, "..", "results", "stage2a", "runs_stationary")
CLOSURES = ["e1c", "e4"]
VS = ["0", "0.3"]
NS = [12, 16, 24]
HALF, SPONGE, RCUT = 5.0, 1.5, 2.5


def csv_path(kind, c, v, n):
    if kind == "stationary" and c == "e1c" and n == 12:
        return os.path.join(R2A, f"e1c_v{v}_n12_s0.1_r1.3_a0.7_p0.csv")
    return os.path.join(R, "runs_stationary" if kind == "stationary" else "runs", f"{c}_v{v}_n{n}.csv")


def load_csv(p):
    if not os.path.exists(p):
        return None, None
    rows, status = [], ""
    for line in open(p):
        if line.startswith("#"):
            status = line[2:].strip()
            continue
        if line.startswith("t,"):
            continue
        rows.append([float(x) for x in line.split(",")])
    return np.array(rows), status


def at(d, t):
    if d is None or len(d) == 0:
        return None
    i = np.argmin(abs(d[:, 0] - t))
    return d[i] if abs(d[i, 0] - t) < 1e-6 else None


def load_bin(c, v, n, t):
    p = os.path.join(R, "runs", f"{c}_v{v}_n{n}_t{t}.bin")
    if not os.path.exists(p):
        return None
    a = np.fromfile(p, dtype="<f8")
    mx, mz = int(a[0]), int(a[1])
    return a[3:].reshape(mx, mx, mz, 3)


def solve_p(q, h):
    f = lambda p: (h[0] ** p - h[1] ** p) / (h[1] ** p - h[2] ** p) - q
    lo, hi = 0.01, 12.0
    if f(lo) * f(hi) > 0:
        return float("nan")
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if f(lo) * f(mid) <= 0:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


def self_conv(c, v, t):
    u = [load_bin(c, v, n, t) for n in NS]
    if any(x is None for x in u):
        return None
    mx, mz = u[0].shape[0], u[0].shape[2]
    x = -HALF + np.arange(mx) / 4.0
    z = np.arange(mz) / 4.0
    X, Y, Z = np.meshgrid(x, x, z, indexing="ij")
    xc = np.sin(float(v) * t) if float(v) != 0 else 0.0  # A = 1, omega = v
    d = np.sqrt((X - xc) ** 2 + Y**2 + Z**2)
    lim = HALF - SPONGE
    m = (d >= RCUT) & (abs(X) <= lim) & (abs(Y) <= lim) & (Z <= lim)
    for a in u:
        m &= a[..., 2] == 1
    w = np.where(Z == 0, 1.0, 2.0)[m]
    nrm = lambda f: np.sqrt(np.sum(w * f[m] ** 2) / np.sum(w))
    d1, d2 = nrm(u[0][..., 0] - u[1][..., 0]), nrm(u[1][..., 0] - u[2][..., 0])
    return d1, d2, solve_p(d1 / d2, [1.0 / n for n in NS])


def orders(e, h):
    p1 = np.log(e[0] / e[1]) / np.log(h[0] / h[1])
    p2 = np.log(e[1] / e[2]) / np.log(h[1] / h[2])
    pl = -np.polyfit(np.log(1 / h), np.log(e), 1)[0] if np.all(np.isfinite(e)) else float("nan")
    return p1, p2, pl


def fmt(x):
    return f"{x:.2e}" if np.isfinite(x) else "–"


def fmtp(x):
    return f"{x:.2f}" if np.isfinite(x) else "–"


def main():
    h = np.array([1.0 / n for n in NS])
    data = {}
    for kind in ["stationary", "shell"]:
        print(f"## Stability ({kind})\n")
        print("| closure | v | n | status | T | E(T/2) | E(T) | ratio | max e_psi out (T/2) | (T) | ratio | uncovered | fill short |")
        print("|---|---|---|---|---|---|---|---|---|---|---|---|---|")
        for c in CLOSURES:
            for v in VS:
                for n in NS:
                    d, st = load_csv(csv_path(kind, c, v, n))
                    data[(kind, c, v, n)] = d
                    if d is None:
                        print(f"| {c} | {v} | M/{n} | not run | | | | | | | | | |")
                        continue
                    if not st.startswith("completed"):
                        last = d[-1]
                        print(f"| {c} | {v} | M/{n} | **{st.split(';')[0]}** (E = {last[4]:.2e}) | | | | | | | | | |")
                        continue
                    T = round(d[-1, 0])
                    a, b = at(d, T / 2), at(d, T)
                    ok = b[4] <= 2 * a[4] and b[5] <= 2 * a[5]
                    print(f"| {c} | {v} | M/{n} | {'stable' if ok else '**growth**'} | {T} | {a[4]:.2e} | {b[4]:.2e} | {b[4] / a[4]:.2f} | {a[5]:.2e} | {b[5]:.2e} | {b[5] / a[5]:.2f} | {int(b[8])} | {int(b[9])} |")
        print()
    for idx, title in [(1, "Error against the exact field outside 2.5M (L2), stationary field"), (4, "Energy-like norm of the error outside the horizon, sqrt(E), stationary field")]:
        print(f"## {title}, and its order\n")
        print("| closure | v | t | M/12 | M/16 | M/24 | p (12-16) | p (16-24) | p (LSQ) |")
        print("|---|---|---|---|---|---|---|---|---|")
        for c in CLOSURES:
            for v in VS:
                for t in [25, 50, 100, 200]:
                    e = []
                    for n in NS:
                        r = at(data[("stationary", c, v, n)], t)
                        val = r[idx] if r is not None else float("nan")
                        e.append(np.sqrt(val) if idx == 4 and np.isfinite(val) else val)
                    e = np.array(e)
                    if not np.isfinite(e[0]) or not np.isfinite(e[1]):
                        continue
                    p1, p2, pl = orders(e, h)
                    print(f"| {c} | {v} | {t} | {fmt(e[0])} | {fmt(e[1])} | {fmt(e[2])} | {fmtp(p1)} | {fmtp(p2)} | {fmtp(pl)} |")
        print()
    print("## Three-grid self-convergence of the shell runs on the shared points (psi, outside 2.5M and the sponge)\n")
    print("| closure | v | t | \\|u12 - u16\\| | \\|u16 - u24\\| | p |")
    print("|---|---|---|---|---|---|")
    for c in CLOSURES:
        for v in VS:
            for t in [50]:
                r = self_conv(c, v, t)
                if r is None:
                    continue
                print(f"| {c} | {v} | {t} | {r[0]:.2e} | {r[1]:.2e} | {fmtp(r[2])} |")
    plot(data)


def plot(data):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    cols = {12: "#257de0", 16: "#f47230", 24: "#00b894"}
    for key, idx, label in [("error", 1, "L2 error of ψ outside 2.5M"), ("energy", 4, "sqrt of the energy-like error norm outside the horizon")]:
        fig, axs = plt.subplots(len(VS), len(CLOSURES), figsize=(10, 6.5), sharex=True, sharey=True)
        for i, v in enumerate(VS):
            for j, c in enumerate(CLOSURES):
                ax = axs[i, j]
                for n in NS:
                    d = data.get(("stationary", c, v, n))
                    if d is None:
                        continue
                    y = np.sqrt(d[:, idx]) if idx == 4 else d[:, idx]
                    ax.semilogy(d[:, 0], y, color=cols[n], lw=1.5, label=f"h = M/{n}")
                    # dashed: scaled by (12/n)^-3 (order 3 would put it on the M/12 curve)
                    if n != 12:
                        s = (12.0 / n) ** -3.0
                        ax.semilogy(d[:, 0], y * s, color=cols[n], lw=1.0, ls="--")
                ax.set_title(f"{c.upper()}, v = {v}", fontsize=10, color="#191919")
                ax.grid(True, color="#e6e6e6", lw=0.6)
                for sp in ["top", "right"]:
                    ax.spines[sp].set_visible(False)
                if i == len(VS) - 1:
                    ax.set_xlabel("t / M", color="#666666")
                if j == 0:
                    ax.set_ylabel(label, color="#666666", fontsize=9)
        for ax in axs.flat:
            if ax.get_lines():
                ax.legend(frameon=False, fontsize=9)
                break
        fig.suptitle(f"Stage 2b: {label}, stationary field (Kerr a = 0.7); dashed: finer grids scaled for order 3", fontsize=10, color="#191919")
        fig.tight_layout()
        fig.savefig(os.path.join(R, f"stationary_{key}.png"), dpi=110)
        plt.close(fig)


if __name__ == "__main__":
    main()
