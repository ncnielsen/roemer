"""Stage 2c analysis: stability, convergence orders and the outcome by the Author's rule for the closures of stage 2c
(E1c + F3', E5, E5 + F3', and the hole-frame copy E5h, E5h + F3') on the grids M/12, M/16, M/24.

python3 tools/stage2c_orders.py            -> prints the tables (markdown) and the outcome; writes the plots into results/stage2c/

Runs (results/stage2c, run_all.sh): runs_stationary/ (the stationary field alone, exact reference at every time) and
runs/ (the shell). At rest F3' never acts (no point is uncovered) and E5h is E5, so the at-rest rows of e1c-f3 are E1c's,
and those of e5-f3, e5h and e5h-f3 are e5's (run once: e1c-f3 and e5 at v = 0). e1c moving is run as a reference (stage
2b's E1c to the longer end times), not judged.

Measures (as stages 2a, 2b): stable = finite to the end and the energy-like error norm and max |e_psi| outside the
horizon at the end no larger than twice their values at half the end time; the L2 error outside 2.5M (and outside the
sponge) and sqrt(E) of the energy-like norm against the exact field, orders per pair and the least-squares slope over
the three grids; the three-grid self-convergence of the shell runs on the shared points (multiples of M/4) at 50, 100,
200M: Q = |u12 - u16| / |u16 - u24|, p from (h1^p - h2^p)/(h2^p - h3^p) = Q.

Order >= 3 (fixed before the runs, README "Measures"): at the three-grid times (every 10M from 30M to the end of the
shortest grid's run, at least 30M) both stationary orders (L2 outside 2.5M and energy; LSQ and the finest pair) >= 3,
and the shell self-convergence >= 3 at 50M and later where all three grids reached that time. The L2 error outside
2.5M is read at the three-grid times as the time-RMS over the window [t - 10M, t] (the far error is small and
noisy: stage 2b's finest grid was still settling at 25M); the energy norm both pointwise and as that RMS.

Four states of a run, from the runner's closing line in the CSV: completed; blew up ("stopped: ..."); stopped by us (no
closing line: the process was ended from outside, so the run is neither stable to that time nor a failure); not run.
A closure fails if any run of it blew up, or completed with growth or an order below 3; it passes only if every run
completed and met the measures; otherwise it is undecided.
"""
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
R = os.environ.get("STAGE2C_DIR", os.path.join(HERE, "..", "results", "stage2c"))
JUDGED = ["e1c-f3", "e5", "e5-f3", "e5h", "e5h-f3"]
CLOSURES = JUDGED + ["e1c"]
# at rest F3' does nothing and E5h is E5: the run that stands for each closure at v = 0
REST_RUN = {"e1c-f3": "e1c-f3", "e1c": "e1c-f3", "e5": "e5", "e5-f3": "e5", "e5h": "e5", "e5h-f3": "e5"}
VS = ["0", "0.3"]
NS = [12, 16, 24]
HALF, SPONGE, RCUT = 5.0, 1.5, 2.5


def run_name(c, v):
    return REST_RUN[c] if v == "0" else c


def csv_path(kind, c, v, n):
    c = run_name(c, v)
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
    p = os.path.join(R, "runs", f"{run_name(c, v)}_v{v}_n{n}_t{t}.bin")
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


def rms_window(d, idx, t, w=10.0):
    if d is None:
        return float("nan")
    m = (d[:, 0] >= t - w - 1e-9) & (d[:, 0] <= t + 1e-9)
    if not np.any(m) or d[-1, 0] < t - 1e-9:
        return float("nan")
    y = d[m, idx]
    return float(np.sqrt(np.mean(y))) if idx == 4 else float(np.sqrt(np.mean(y**2)))


def stability(d, st):
    """(True stable / False failed / None undecided, text)."""
    if d is None:
        return None, "not run"
    if st.startswith("stopped"):
        return False, f"blew up at {d[-1, 0]:.0f}M"
    if not st.startswith("completed"):
        return None, f"stopped by us at {d[-1, 0]:.0f}M"
    T = round(d[-1, 0])
    a, b = at(d, T / 2), at(d, T)
    ok = b[4] <= 2 * a[4] and b[5] <= 2 * a[5]
    return ok, f"{'stable' if ok else 'growth'} to {T}M (E ratio {b[4] / a[4]:.2f}, max ratio {b[5] / a[5]:.2f})"


def main():
    h = np.array([1.0 / n for n in NS])
    data, stab = {}, {}
    for kind in ["stationary", "shell"]:
        print(f"## Stability ({kind})\n")
        print("| closure | v | n | status | T | E(T/2) | E(T) | ratio | max e_psi out (T/2) | (T) | ratio | uncovered | fill short | copies not one way (last) |")
        print("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
        for c in CLOSURES:
            for v in VS:
                for n in NS:
                    d, st = load_csv(csv_path(kind, c, v, n))
                    data[(kind, c, v, n)] = d
                    stab[(kind, c, v, n)] = stability(d, st)
                    tag = c if run_name(c, v) == c else f"{c} (= {run_name(c, v)})"
                    if d is None:
                        print(f"| {tag} | {v} | M/{n} | not run | | | | | | | | | | |")
                        continue
                    if not st.startswith("completed"):
                        last = d[-1]
                        txt = stab[(kind, c, v, n)][1]
                        txt = f"**{txt}**" if st.startswith("stopped") else txt
                        print(f"| {tag} | {v} | M/{n} | {txt} (E = {last[4]:.2e}, max e_psi {last[5]:.2e}) | | | | | | | | {int(last[8])} | {int(last[9])} | {int(last[12])} |")
                        continue
                    T = round(d[-1, 0])
                    a, b = at(d, T / 2), at(d, T)
                    ok = stab[(kind, c, v, n)][0]
                    tw = int(b[12]) if d.shape[1] > 12 else 0
                    print(f"| {tag} | {v} | M/{n} | {'stable' if ok else '**growth**'} | {T} | {a[4]:.2e} | {b[4]:.2e} | {b[4] / a[4]:.2f} | {a[5]:.2e} | {b[5]:.2e} | {b[5] / a[5]:.2f} | {int(b[8])} | {int(b[9])} | {tw} |")
        print()
    orders_at = {}
    for idx, title in [(1, "Error against the exact field outside 2.5M (L2), stationary field"), (4, "Energy-like norm of the error outside the horizon, sqrt(E), stationary field")]:
        print(f"## {title}, and its order (pointwise at t; and the RMS over [t - 10M, t])\n")
        print("| closure | v | t | M/12 | M/16 | M/24 | p (12-16) | p (16-24) | p (LSQ) | RMS: p (12-16) | p (16-24) | p (LSQ) |")
        print("|---|---|---|---|---|---|---|---|---|---|---|---|")
        for c in CLOSURES:
            for v in VS:
                ds = [data[("stationary", c, v, n)] for n in NS]
                if any(d is None for d in ds):
                    continue
                t_end = min(d[-1, 0] for d in ds)
                times = [25] + list(range(30, int(t_end) + 1, 10)) + ([200] if t_end >= 200 else [])
                for t in sorted(set(times)):
                    e = []
                    for d in ds:
                        r = at(d, t)
                        val = r[idx] if r is not None else float("nan")
                        e.append(np.sqrt(val) if idx == 4 and np.isfinite(val) else val)
                    e = np.array(e)
                    er = np.array([rms_window(d, idx, t) for d in ds])
                    if not np.all(np.isfinite(e)):
                        continue
                    p1, p2, pl = orders(e, h)
                    q1, q2, ql = orders(er, h) if np.all(np.isfinite(er)) else (float("nan"),) * 3
                    orders_at[(idx, c, v, t)] = (p1, p2, pl, q1, q2, ql)
                    print(f"| {c} | {v} | {t} | {fmt(e[0])} | {fmt(e[1])} | {fmt(e[2])} | {fmtp(p1)} | {fmtp(p2)} | {fmtp(pl)} | {fmtp(q1)} | {fmtp(q2)} | {fmtp(ql)} |")
        print()
    print("## Three-grid self-convergence of the shell runs on the shared points (psi, outside 2.5M and the sponge)\n")
    print("| closure | v | t | \\|u12 - u16\\| | \\|u16 - u24\\| | p |")
    print("|---|---|---|---|---|---|")
    sc = {}
    for c in CLOSURES:
        for v in VS:
            for t in [50, 100, 200]:
                r = self_conv(c, v, t)
                if r is None:
                    continue
                sc[(c, v, t)] = r[2]
                print(f"| {c} | {v} | {t} | {r[0]:.2e} | {r[1]:.2e} | {fmtp(r[2])} |")
    print()
    print("## Outcome by the rule (judged closures; stable on all three grids at both speeds with order >= 3)\n")
    verdict = {}
    for c in JUDGED:
        why, open_ = [], []
        for kind in ["stationary", "shell"]:
            for v in VS:
                for n in NS:
                    ok, txt = stab[(kind, c, v, n)]
                    if ok is False:
                        why.append(f"{kind}, v = {v}, M/{n}: {txt}")
                    elif ok is None:
                        open_.append(f"{kind}, v = {v}, M/{n}: {txt}")
        for v in VS:
            ts = sorted(t for (i, cc, vv, t) in orders_at if i == 4 and cc == c and vv == v and t >= 30)
            if not ts:
                open_.append(f"v = {v}: no three-grid time >= 30M, orders not tested")
            for t in ts:
                p_e = orders_at[(4, c, v, t)]
                p_l = orders_at.get((1, c, v, t))
                need = [p_e[1], p_e[2], p_e[4], p_e[5]] + ([p_l[4], p_l[5]] if p_l else [float("nan")])
                if not all(np.isfinite(x) and x >= 3.0 for x in need):
                    why.append(f"v = {v}, t = {t}: orders (energy finest, LSQ, RMS finest, RMS LSQ; L2 RMS finest, LSQ) = " + ", ".join(fmtp(x) for x in need))
            for t in [50, 100, 200]:
                if (c, v, t) not in sc:
                    open_.append(f"v = {v}: no shell self-convergence at {t}M")
                elif not (np.isfinite(sc[(c, v, t)]) and sc[(c, v, t)] >= 3.0):
                    why.append(f"v = {v}: shell self-convergence {fmtp(sc[(c, v, t)])} at {t}M")
        verdict[c] = "fails" if why else "undecided" if open_ else "passes"
        print(f"- **{c}: {verdict[c]}** - " + "; ".join(why if why else open_))
    print()
    passed = [c for c in JUDGED if verdict[c] == "passes"]
    undecided = [c for c in JUDGED if verdict[c] == "undecided"]
    if passed:
        print(f"**Outcome: the Cartesian route** ({', '.join(passed)} stable on all three grids at both speeds with order >= 3).")
    elif undecided:
        print(f"**Outcome: open** ({', '.join(undecided)} undecided: runs missing or stopped by us).")
    else:
        print("**Outcome: the fallback (comoving shells)**: every judged closure failed.")
    plot(data)


def plot(data):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    cols = {12: "#257de0", 16: "#f47230", 24: "#00b894"}
    for key, idx, label in [("error", 1, "L2 error of ψ outside 2.5M"), ("energy", 4, "√E, energy-like error norm")]:
        fig, axs = plt.subplots(len(VS), len(CLOSURES), figsize=(18, 6.5), sharex=True, sharey="col", squeeze=False)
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
        fig.suptitle(f"Stage 2c: {label}, stationary field (Kerr a = 0.7); dashed: finer grids scaled for order 3", fontsize=10, color="#191919")
        fig.tight_layout()
        fig.savefig(os.path.join(R, f"stationary_{key}.png"), dpi=110)
        plt.close(fig)


if __name__ == "__main__":
    main()
