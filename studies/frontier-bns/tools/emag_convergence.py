#!/usr/bin/env python3
"""Does the magnetic energy of an isolated magnetised star decay less as the grid is refined? (0.10 gate, G4.)

Usage:
    emag_convergence.py RUN.h5:H [RUN.h5:H ...] [--t-fix T ...] [--fit-from 100] [--horizon-ms 17.6]
                        [--h-target 0.12] [--out DIR]

Each argument is a run's output file `<name>.h5` (the runs of runs/emag_star_{coarse,medium,fine}.toml) and its
finest spacing H, e.g. `emag_star_coarse.h5:0.25 emag_star_medium.h5:0.15 emag_star_fine.h5:0.12`. Two runs are
enough for a two-point order; three give the order without assuming the continuum loss. The script reads each
file's `magnetic` series (t, E_mag, divB_max, divB_L2, B_max; E_mag in M_sun c^2), prints and writes into --out
(default ./emag_out) `emag.md` (the table and the verdict) and `emag.png` (E_mag/E_mag(0) against t in ms; the
loss at the fixed times against h on log axes). The table also gives B_max at t = 0 in gauss (the paper's is
3.6e16 G at the same E_mag; the coarse grid's is 5.2e16 G).

What it computes (README, "Magnetised-star convergence test"):

  - L_h(t) = 1 - E_mag(t)/E_mag(0), the fractional loss, at the fixed times --t-fix (default: the last time all
    runs reach, and half of it), each the mean over +-0.25 ms to average the star's oscillations;
  - the decay rate: a straight-line fit of ln E_mag against t from --fit-from (default t = 100, after the
    initial relaxation) to the run's end, as an e-folding time tau (ms); a positive rate is a loss;
  - the order of convergence of the loss at each fixed time:
      * pairwise, assuming the continuum loss vanishes (an isolated star in equilibrium keeps its field in ideal
        MHD over these times): p = ln(L_1/L_2) / ln(h_1/h_2);
      * with three runs, the three-point order with the continuum loss L_inf free: L_h = L_inf + C h^p solved
        from the three losses (bisection on p in (L_1 - L_2)/(L_2 - L_3) = (h_1^p - h_2^p)/(h_2^p - h_3^p));
  - the loss at the frontier run's merger time (--horizon-ms, default 17.6 ms) at the paper's standard resolution
    (--h-target, default 0.12 = 177 m): the decay rate at h-target (measured if a run has that spacing, otherwise
    Richardson-extrapolated from the two finest runs with the measured pairwise order, not below 1), continued in
    time from the last common time as an exponential: L = 1 - (1 - L_last) exp(-(horizon - t_last)/tau), with
    L_last the loss there (extrapolated likewise when no run has h-target);
  - rule 2 (README): whether the coarsest run's e-folding time is within a factor 2 of the binary's
    (17.6 ms / ln 6.6 = 9.3 ms), i.e. whether the star at rest accounts for the binary's loss at all.

The decision rule (written before the runs, README): the losses shrink with resolution at an order >= 1.5 AND the
extrapolated loss over 17.6 ms at 177 m is < 30 %  ->  RESOLUTION (the coarse frontier run's decay is numerical
diffusion that converges away); otherwise  ->  CODE (suspect a code error, investigate). With only two runs the
order is the pairwise one.

Units: one time unit G M_sun/c^3 = 4.92549e-3 ms; M_sun c^2 = 1.78709e54 erg. Needs h5py, numpy, matplotlib.
"""
import argparse
import math
import os
import sys

import h5py
import numpy as np

T_MS = 4.92549e-3          # ms per code time unit
E_ERG = 1.78709e54         # erg per M_sun c^2
B_GAUSS = 8.351966458e19   # gauss per code unit of field (mhd::B_UNIT_GAUSS)
ORDER_MIN = 1.5            # the rule's order
LOSS_MAX = 0.30            # the rule's largest loss at h-target over the horizon


def read_magnetic(path):
    with h5py.File(path, "r") as f:
        if "magnetic" not in f:
            sys.exit(f"{path}: no `magnetic` series (was [[observe]] kind = \"magnetic\" in the run file?)")
        g = f["magnetic"]
        t = np.asarray(g["t"][:], dtype=float)
        e = np.asarray(g["E_mag"][:], dtype=float)
        extra = {k: np.asarray(g[k][:], dtype=float) for k in g if k not in ("t", "E_mag")}
    ok = np.isfinite(e)
    if not ok.all():
        print(f"warning: {path}: {np.count_nonzero(~ok)} non-finite E_mag samples dropped", file=sys.stderr)
    return t[ok], e[ok], {k: v[ok] for k, v in extra.items()}


def mean_near(t, y, t0, half_ms=0.25):
    half = half_ms / T_MS
    m = (t >= t0 - half) & (t <= t0 + half)
    if not m.any():
        return float(np.interp(t0, t, y))
    return float(np.mean(y[m]))


def decay_fit(t, e, t_from):
    m = t >= t_from
    if np.count_nonzero(m) < 3:
        return float("nan"), float("nan")
    slope, _ = np.polyfit(t[m], np.log(e[m]), 1)
    rate = -slope                       # per code unit; positive = loss
    tau_ms = (1.0 / rate) * T_MS if rate != 0 else float("inf")
    return rate, tau_ms


def order_pair(l1, l2, h1, h2):
    if l1 <= 0 or l2 <= 0:
        return float("nan")
    return math.log(l1 / l2) / math.log(h1 / h2)


def order_three(ls, hs):
    """L_h = L_inf + C h^p through three points (hs decreasing); returns (p, L_inf) or (nan, nan)."""
    (l1, l2, l3), (h1, h2, h3) = ls, hs
    if (l2 - l3) == 0:
        return float("nan"), float("nan")
    r = (l1 - l2) / (l2 - l3)
    f = lambda p: (h1 ** p - h2 ** p) / (h2 ** p - h3 ** p) - r
    lo, hi = 0.05, 12.0
    if f(lo) * f(hi) > 0:
        return float("nan"), float("nan")
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if f(lo) * f(mid) <= 0:
            hi = mid
        else:
            lo = mid
    p = 0.5 * (lo + hi)
    c = (l1 - l2) / (h1 ** p - h2 ** p)
    return p, l1 - c * h1 ** p


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("runs", nargs="+", help="RUN.h5:H (finest spacing H)")
    ap.add_argument("--t-fix", type=float, nargs="*", default=None, help="fixed times (code units)")
    ap.add_argument("--fit-from", type=float, default=100.0)
    ap.add_argument("--horizon-ms", type=float, default=17.6)
    ap.add_argument("--h-target", type=float, default=0.12)
    ap.add_argument("--out", default="emag_out")
    a = ap.parse_args()

    runs = []
    for s in a.runs:
        path, _, h = s.rpartition(":")
        if not path:
            sys.exit(f"{s}: give RUN.h5:H")
        t, e, extra = read_magnetic(path)
        runs.append({"path": path, "h": float(h), "t": t, "e": e, "extra": extra})
    runs.sort(key=lambda r: -r["h"])          # coarse first
    if len(runs) < 2:
        print("warning: one run gives no order; the decay only", file=sys.stderr)

    t_common = min(r["t"][-1] for r in runs)
    t_fix = a.t_fix if a.t_fix else [0.5 * t_common, t_common - 0.25 / T_MS]
    lines = []
    out = lines.append
    out("# Magnetised-star convergence test: E_mag against resolution\n")
    out("| run | h (m) | E_mag(0) (erg) | last t (ms) | " + " | ".join(f"loss at {tf * T_MS:.2f} ms" for tf in t_fix)
        + " | e-folding time (ms) | B_max(0) (G) | max div B (last) |")
    out("|---|---|---|---|" + "---|" * len(t_fix) + "---|---|---|")
    for r in runs:
        e0 = r["e"][0]
        r["loss"] = [1.0 - mean_near(r["t"], r["e"], tf) / e0 for tf in t_fix]
        r["rate"], r["tau_ms"] = decay_fit(r["t"], r["e"], a.fit_from)
        div = r["extra"].get("divB_max")
        div_s = f"{div[-1]:.1e}" if div is not None and len(div) else "—"
        bmax = r["extra"].get("B_max")
        bmax_s = f"{bmax[0] * B_GAUSS:.2e}" if bmax is not None and len(bmax) else "—"
        out(f"| {os.path.basename(r['path'])} | {r['h']} ({r['h'] * 1476.6:.0f}) | {e0 * E_ERG:.3e} | "
            f"{r['t'][-1] * T_MS:.2f} | " + " | ".join(f"{100 * l:.2f} %" for l in r["loss"])
            + f" | {r['tau_ms']:.1f} | {bmax_s} | {div_s} |")

    # orders
    out("")
    orders = []
    for k, tf in enumerate(t_fix):
        parts = []
        for i in range(len(runs) - 1):
            p = order_pair(runs[i]["loss"][k], runs[i + 1]["loss"][k], runs[i]["h"], runs[i + 1]["h"])
            parts.append(f"h {runs[i]['h']}→{runs[i + 1]['h']}: p = {p:.2f}")
            orders.append(p)
        if len(runs) >= 3:
            p3, linf = order_three([r["loss"][k] for r in runs[-3:]], [r["h"] for r in runs[-3:]])
            parts.append(f"three-point p = {p3:.2f}, continuum loss {100 * linf:.2f} %")
            if np.isfinite(p3):
                orders.append(p3)
        out(f"- order of the loss at t = {tf:.0f} ({tf * T_MS:.2f} ms): " + "; ".join(parts))
    rate_pairs = []
    for i in range(len(runs) - 1):
        p = order_pair(runs[i]["rate"], runs[i + 1]["rate"], runs[i]["h"], runs[i + 1]["h"])
        rate_pairs.append(p)
        out(f"- order of the decay rate, h {runs[i]['h']}→{runs[i + 1]['h']}: p = {p:.2f}")

    # loss at the horizon at h-target: the loss already made by the last common time, continued as an exponential
    # with the late decay rate
    t_last = t_fix[-1]
    tgt = [r for r in runs if abs(r["h"] - a.h_target) < 1e-9]
    if tgt:
        rate_t, l_last, how = tgt[0]["rate"], tgt[0]["loss"][-1], "measured"
    elif len(runs) >= 2:
        r1, r2 = runs[-2], runs[-1]
        p = rate_pairs[-1] if rate_pairs and np.isfinite(rate_pairs[-1]) else 1.0
        p = max(p, 1.0)
        pl = order_pair(r1["loss"][-1], r2["loss"][-1], r1["h"], r2["h"])
        pl = max(pl, 1.0) if np.isfinite(pl) else 1.0
        rate_t = r2["rate"] * (a.h_target / r2["h"]) ** p
        l_last = r2["loss"][-1] * (a.h_target / r2["h"]) ** pl
        how = f"extrapolated from h = {r2['h']} (rate order {p:.2f}, loss order {pl:.2f}, each at least 1)"
    else:
        rate_t, l_last, how = runs[0]["rate"], runs[0]["loss"][-1], "the only run's"
    horizon = a.horizon_ms / T_MS
    loss_h = (1.0 - (1.0 - l_last) * math.exp(-max(rate_t, 0.0) * max(horizon - t_last, 0.0))
              if np.isfinite(rate_t) else float("nan"))
    out(f"- loss over {a.horizon_ms} ms at h = {a.h_target} ({a.h_target * 1476.6:.0f} m), {how}: "
        f"{100 * loss_h:.1f} % (the frontier coarse run: 85 %, E_mag ×1/6.6 from t = 0 to the merger)")
    tau_bns = a.horizon_ms / math.log(6.6)
    coarse = runs[0]
    out(f"- rule 2 (README): the coarsest static run's e-folding time {coarse['tau_ms']:.1f} ms against the binary's "
        f"{tau_bns:.1f} ms: " + ("accounts for the binary's loss (within a factor 2)" if coarse["tau_ms"] <= 2 * tau_bns
                                 else "does NOT account for the binary's loss: run emag_star_coarse_moving.toml"))

    good = [p for p in orders if np.isfinite(p)]
    p_min = min(good) if good else float("nan")
    shrink = all(runs[i]["loss"][k] > runs[i + 1]["loss"][k] for k in range(len(t_fix)) for i in range(len(runs) - 1))
    verdict = "RESOLUTION" if (shrink and np.isfinite(p_min) and p_min >= ORDER_MIN and loss_h < LOSS_MAX) else "CODE"
    out("")
    out(f"**Rule:** losses shrink with h at every fixed time: {'yes' if shrink else 'no'}; smallest order "
        f"{p_min:.2f} (needs ≥ {ORDER_MIN}); loss over {a.horizon_ms} ms at {a.h_target}: {100 * loss_h:.1f} % "
        f"(needs < {100 * LOSS_MAX:.0f} %)  →  **{verdict}**"
        + ("" if verdict == "RESOLUTION" else " (suspect the code: investigate before finer BNS runs)"))
    text = "\n".join(lines)
    print(text)

    os.makedirs(a.out, exist_ok=True)
    with open(os.path.join(a.out, "emag.md"), "w") as fh:
        fh.write(text + "\n")
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(1, 2, figsize=(11, 4))
        for r in runs:
            ax[0].plot(r["t"] * T_MS, r["e"] / r["e"][0], label=f"h = {r['h']} ({r['h'] * 1476.6:.0f} m)")
        ax[0].set_xlabel("t (ms)")
        ax[0].set_ylabel("E_mag / E_mag(0)")
        ax[0].legend()
        hs = np.array([r["h"] for r in runs])
        for k, tf in enumerate(t_fix):
            ls = np.array([r["loss"][k] for r in runs])
            ok = ls > 0
            ax[1].loglog(hs[ok], ls[ok], "o-", label=f"t = {tf * T_MS:.2f} ms")
        if len(hs):
            ref = np.array([hs.min(), hs.max()])
            l0 = max(max(r["loss"]) for r in runs)
            if l0 > 0:
                ax[1].loglog(ref, l0 * (ref / hs.max()) ** 2, "k:", label="order 2")
                ax[1].loglog(ref, l0 * (ref / hs.max()) ** 1.5, "k--", label="order 1.5")
        ax[1].set_xlabel("finest spacing h")
        ax[1].set_ylabel("1 - E_mag/E_mag(0)")
        ax[1].legend()
        fig.tight_layout()
        fig.savefig(os.path.join(a.out, "emag.png"), dpi=120)
    except ImportError:
        print("matplotlib not found: no plot", file=sys.stderr)


if __name__ == "__main__":
    main()
