#!/usr/bin/env python3
"""The tables and the figure of README.md from series/*.csv (the output of `magnetised_star::experiment`).

    analyse.py [--times 96 211 300 400 507] [--plot]

Fractions are of the initial energy. loss: of E_mag (the check's quantity), of E_α (½∫α√γB²); work: −∫P dt, what the
Lorentz force gave the fluid; rest: loss of E_α less the work (the scheme's part, with the budget's own error). The
order between two spacings takes the continuum loss as zero, as the check does: ln(L1/L2)/ln(h1/h2)."""
import argparse
import math
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
SERIES = os.path.join(HERE, "..", "series")
HS = (0.5, 0.35, 0.25)
# the full runs (results/emag_diagnosis/README.md, the table and the text; frontier-bns/README.md at t = 507)
FULL = {0.25: {96: 0.0668, 211: 0.1260, 507: 0.242}, 0.15: {96: 0.0256, 211: 0.0804, 507: 0.215}}


def read(run, h):
    path = os.path.join(SERIES, f"{run}_h{h}.csv")
    if not os.path.exists(path):
        return None
    rows = [l.strip() for l in open(path)]
    cols = next(r for r in rows if r.startswith("t,")).split(",")
    d = np.array([[float(x) for x in r.split(",")] for r in rows if r[:1].isdigit()])
    s = {c: d[:, i] for i, c in enumerate(cols)}
    ea = s["E_alpha"][0]
    o = {"t": s["t"], "loss": 1 - s["E_mag"] / s["E_mag"][0], "loss_a": 1 - s["E_alpha"] / ea, "work": -s["work"] / ea}
    o["rest"] = o["loss_a"] - o["work"]
    o["kin"] = (s["E_kin_mer"] + s["E_kin_phi"]) / ea
    o["outside"] = s["E_alpha_outside"] / ea
    o["tor"] = s["E_alpha_tor"] / s["E_alpha"]
    o["interventions"] = s["interventions"]
    return o


def at(o, k, t):
    return float(np.interp(t, o["t"], o[k])) if o is not None and o["t"][-1] >= t - 1e-6 else float("nan")


def order(a, b, h1, h2):
    return math.log(a / b) / math.log(h1 / h2) if a > 0 and b > 0 else float("nan")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--times", type=float, nargs="*", default=[48, 96, 211, 300, 400, 507])
    ap.add_argument("--plot", action="store_true")
    a = ap.parse_args()
    runs = {(r, h): read(r, h) for r in "AB" for h in HS}
    for r in "AB":
        for k in ("loss", "loss_a", "work", "rest", "kin", "outside"):
            print(f"{r} {k}: t | " + " | ".join(f"h={h}" for h in HS) + " | order 0.5/0.35, 0.35/0.25")
            for t in a.times:
                v = [at(runs[r, h], k, t) for h in HS]
                if all(math.isnan(x) for x in v):
                    continue
                print(f"  {t:.0f} | " + " | ".join(f"{x:.3e}" for x in v) + f" | {order(v[0], v[1], .5, .35):.2f}, {order(v[1], v[2], .35, .25):.2f}")
        print(f"{r} last t, interventions:", [(h, o["t"][-1], o["interventions"][-1]) for h in HS if (o := runs[r, h])])
    for t in (96, 211, 507):
        x = runs["A", 0.25], runs["A", 0.35]
        if any(o is None for o in x) or math.isnan(at(x[0], "rest", t)):
            continue
        p = order(at(x[1], "rest", t), at(x[0], "rest", t), 0.35, 0.25)
        w, n = at(x[0], "work", t), at(x[0], "rest", t)
        print(f"t={t}: rest's order {p:.2f}; one level h=0.25 loss of E_mag {at(x[0], 'loss', t):.4f} (full run {FULL[0.25][t]}); work + rest continued to h=0.15: {w + n * 0.6 ** p:.4f} (full run {FULL[0.15][t]})")
    if a.plot:
        plot(runs)


def plot(runs):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 3, figsize=(16, 4.6), sharey=True)
    col = {0.5: "tab:green", 0.35: "tab:orange", 0.25: "tab:blue"}
    for h in HS:
        o = runs["A", h]
        if o is not None:
            ax[0].plot(o["t"], o["loss_a"], color=col[h], label=f"loss, h = {h}")
            ax[0].plot(o["t"], o["work"], "--", color=col[h], label=f"work on the matter, h = {h}")
            ax[1].plot(o["t"], o["rest"], color=col[h], label=f"loss − work, h = {h}")
        name = {0.25: "coarse"}.get(h)
        if name:
            import h5py
            with h5py.File(os.path.join(HERE, "..", "card", f"emag_star_{name}_weak.h5")) as f:
                e = f["magnetic/E_mag"][:]
                ax[1].plot(f["magnetic/t"][:], 1 - e / e[0], "k:", lw=2, label="full run with B/100, h = 0.25: loss")
            with h5py.File(os.path.join(HERE, "..", "card", "emag_star_medium_weak.h5")) as f:
                e = f["magnetic/E_mag"][:]
                ax[1].plot(f["magnetic/t"][:], 1 - e / e[0], "k-.", label="full run with B/100, h = 0.15: loss")
        o = runs["B", h]
        if o is not None:
            ax[2].plot(o["t"], o["loss_a"], color=col[h], label=f"loss, h = {h}")
            ax[2].plot(o["t"], o["work"], "--", color=col[h], label=f"work, h = {h}")
    for x, t in zip(ax, ("the check's star (field not in balance)", "the same star: the scheme's part", "a star in balance with its field")):
        x.set(title=t, xlabel="t (507 = 2.5 ms)")
        x.legend(fontsize=7)
        x.grid(alpha=0.3)
    ax[0].set(ylabel="fraction of the initial energy", ylim=(-0.02, 0.6))
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "..", "magnetised_star.png"), dpi=110)


if __name__ == "__main__":
    main()
