"""Stage 2a analysis: stability and convergence orders of the excision closures (results/stage2a/runs).

python3 tools/stage2a_orders.py [runs_dir] [tag suffix]   -> prints the tables (markdown) and writes the PNG plots
<runs_dir>_error.png and <runs_dir>_energy.png next to the runs directory. The stationary runs carry the suffix
_s0.1_r1.3_a0.7_p0.

Stability: finite to 200M and the energy-like error norm and max |e_psi| outside the horizon at 200M no larger than
twice their values at 100M. Orders: (a) the L2 error against the exact stationary field outside 2.5M (and outside the
sponge) at t = 100, 200M, least-squares slope over the three grids and per pair; (b) three-grid self-convergence on the
shared points (multiples of M/3) at t = 50, 100, 200M: Q = |u6 - u9| / |u9 - u12|, p from
(h1^p - h2^p)/(h2^p - h3^p) = Q.
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
RUNS = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "..", "results", "stage2a", "runs")
SUFFIX = sys.argv[2] if len(sys.argv) > 2 else ""
CLOSURES = ["e1q", "e1c", "e3"]
VS = ["0", "0.3"]
NS = [6, 9, 12]
HALF, SPONGE, RCUT = 5.0, 1.5, 2.5


def load_csv(c, v, n):
    p = os.path.join(RUNS, f"{c}_v{v}_n{n}{SUFFIX}.csv")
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
    i = np.argmin(abs(d[:, 0] - t))
    return d[i] if abs(d[i, 0] - t) < 1e-6 else None


def load_bin(c, v, n, t):
    p = os.path.join(RUNS, f"{c}_v{v}_n{n}{SUFFIX}_t{t}.bin")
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
    x = -HALF + np.arange(mx) / 3.0
    z = np.arange(mz) / 3.0
    X, Y, Z = np.meshgrid(x, x, z, indexing="ij")
    xc = np.sin(float(v) * t) if float(v) != 0 else 0.0  # A = 1, omega = v
    d = np.sqrt((X - xc) ** 2 + Y ** 2 + Z ** 2)
    lim = HALF - SPONGE
    m = (d >= RCUT) & (abs(X) <= lim) & (abs(Y) <= lim) & (Z <= lim)
    for a in u:
        m &= a[..., 2] == 1
    w = np.where(Z == 0, 1.0, 2.0)[m]
    nrm = lambda f: np.sqrt(np.sum(w * f[m] ** 2) / np.sum(w))
    d1, d2 = nrm(u[0][..., 0] - u[1][..., 0]), nrm(u[1][..., 0] - u[2][..., 0])
    h = [1.0 / n for n in NS]
    return d1, d2, solve_p(d1 / d2, h)


def main():
    h = np.array([1.0 / n for n in NS])
    print("## Stability (to 200M)\n")
    print("| closure | v | n | status | E(100) | E(200) | E(200)/E(100) | max e_psi out (100) | (200) | ratio | uncovered | fill short |")
    print("|---|---|---|---|---|---|---|---|---|---|---|---|")
    data = {}
    for c in CLOSURES:
        for v in VS:
            for n in NS:
                d, st = load_csv(c, v, n)
                data[(c, v, n)] = d
                if d is None:
                    print(f"| {c} | {v} | M/{n} | not run | | | | | | | | |")
                    continue
                a, b = at(d, 100), at(d, 200)
                if a is None or b is None:
                    last = d[-1]
                    print(f"| {c} | {v} | M/{n} | **{st}** (last t = {last[0]:.0f}, E = {last[4]:.2e}) | | | | | | | | |")
                    continue
                print(f"| {c} | {v} | M/{n} | {'stable' if b[4] <= 2 * a[4] and b[5] <= 2 * a[5] else '**growth**'} | {a[4]:.2e} | {b[4]:.2e} | {b[4] / a[4]:.2f} | {a[5]:.2e} | {b[5]:.2e} | {b[5] / a[5]:.2f} | {int(b[8])} | {int(b[9])} |")
    print("\n## Error against the exact field outside 2.5M (L2), and its order\n")
    print("| closure | v | t | M/6 | M/9 | M/12 | p (6-9) | p (9-12) | p (LSQ) |")
    print("|---|---|---|---|---|---|---|---|---|")
    for c in CLOSURES:
        for v in VS:
            for t in [50, 100, 200]:
                e = []
                for n in NS:
                    d = data[(c, v, n)]
                    r = at(d, t) if d is not None else None
                    e.append(r[1] if r is not None else float("nan"))
                if not np.any(np.isfinite(e)):
                    continue
                e = np.array(e)
                p1 = np.log(e[0] / e[1]) / np.log(h[0] / h[1])
                p2 = np.log(e[1] / e[2]) / np.log(h[1] / h[2])
                pl = -np.polyfit(np.log(1 / h), np.log(e), 1)[0] if np.all(np.isfinite(e)) else float("nan")
                print(f"| {c} | {v} | {t} | {e[0]:.2e} | {e[1]:.2e} | {e[2]:.2e} | {p1:.2f} | {p2:.2f} | {pl:.2f} |")
    print("\n## Energy-like norm of the error outside the horizon: sqrt(E) and its order\n")
    print("| closure | v | t | M/6 | M/9 | M/12 | p (6-9) | p (9-12) | p (LSQ) |")
    print("|---|---|---|---|---|---|---|---|---|")
    for c in CLOSURES:
        for v in VS:
            for t in [50, 100, 200]:
                e = []
                for n in NS:
                    d = data[(c, v, n)]
                    r = at(d, t) if d is not None else None
                    e.append(np.sqrt(r[4]) if r is not None else float("nan"))
                e = np.array(e)
                if not np.all(np.isfinite(e)):
                    continue
                p1 = np.log(e[0] / e[1]) / np.log(h[0] / h[1])
                p2 = np.log(e[1] / e[2]) / np.log(h[1] / h[2])
                pl = -np.polyfit(np.log(1 / h), np.log(e), 1)[0]
                print(f"| {c} | {v} | {t} | {e[0]:.2e} | {e[1]:.2e} | {e[2]:.2e} | {p1:.2f} | {p2:.2f} | {pl:.2f} |")
    print("\n## Three-grid self-convergence on the shared points (psi, outside 2.5M and the sponge)\n")
    print("| closure | v | t | \\|u6 - u9\\| | \\|u9 - u12\\| | p |")
    print("|---|---|---|---|---|---|")
    for c in CLOSURES:
        for v in VS:
            for t in [50, 100, 200]:
                r = self_conv(c, v, t)
                if r is None:
                    continue
                else:
                    print(f"| {c} | {v} | {t} | {r[0]:.2e} | {r[1]:.2e} | {r[2]:.2f} |")
    plot(data)


def plot(data):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    cols = {6: "#257de0", 9: "#f47230", 12: "#00b894"}
    for key, idx, label in [("error", 1, "L2 error of ψ outside 2.5M"), ("energy", 4, "energy-like error norm outside the horizon")]:
        fig, axs = plt.subplots(len(VS), len(CLOSURES), figsize=(12, 6.5), sharex=True, sharey=True)
        for i, v in enumerate(VS):
            for j, c in enumerate(CLOSURES):
                ax = axs[i, j]
                for n in NS:
                    d = data.get((c, v, n))
                    if d is None:
                        continue
                    ax.semilogy(d[:, 0], d[:, idx], color=cols[n], lw=1.5, label=f"h = M/{n}")
                ax.set_title(f"{c.upper()}, v = {v}", fontsize=10, color="#191919")
                ax.grid(True, color="#e6e6e6", lw=0.6)
                for s in ["top", "right"]:
                    ax.spines[s].set_visible(False)
                if i == len(VS) - 1:
                    ax.set_xlabel("t / M", color="#666666")
                if j == 0:
                    ax.set_ylabel(label, color="#666666", fontsize=9)
        for ax in axs.flat:
            if ax.get_lines():
                ax.legend(frameon=False, fontsize=9)
                break
        for i, v in enumerate(VS):
            for j, c in enumerate(CLOSURES):
                if not axs[i, j].get_lines():
                    axs[i, j].text(0.5, 0.5, "not run", ha="center", va="center", color="#666666", transform=axs[i, j].transAxes)
        fig.suptitle(f"Stage 2a: {label} (Kerr a = 0.7)", fontsize=11, color="#191919")
        fig.tight_layout()
        base = os.path.basename(os.path.normpath(RUNS))
        fig.savefig(os.path.join(RUNS, "..", f"{base}_{key}.png"), dpi=110)
        plt.close(fig)


if __name__ == "__main__":
    main()
