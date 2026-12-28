"""results/long.png: long_figure.py SPECTRE_RUNS OUR_MAPS      (folders with B_third_long, and with low and medium)
the gauge constraint and the metric's error by shell against time, each over its own mean of 100M to 200M; prints the last 200M's time for a factor e."""
import os, sys
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import begins
W, O = sys.argv[1:3]
col = ["#0d366b", "#2a78d6", "#86b6ef", "#eb6834"]; names = ["2.1–4.2M", "4.2–8.4M", "8.4–16M", "16–32M"]
runs = [("SpECTRE B, 11 points", begins.spectre(os.path.join(W, "B_third_long")), [f"Shell{i}" for i in range(1, 5)]),
        ("Roemer, middle grid", begins.ours(os.path.join(O, "medium")), ["2.1-4.2", "4.2-8.4", "8.4-16", "16-32"])]
low = begins.ours(os.path.join(O, "low"))
fig, ax = plt.subplots(2, 2, figsize=(11, 7), sharex=True, sharey="row", constrained_layout=True)
for j, (title, S, keys) in enumerate(runs):
    for i, what in ((0, "gauge constraint"), (1, "error of the metric")):
        a = ax[i, j]
        for k, c, n in zip(keys, col, names):
            t, y = S["shells", k][0], S["shells", k][1 + i]; b = np.arange(0, t[-1] - 19, 20)
            m = np.array([y[(t >= q) & (t < q + 20)].mean() for q in b]); a.semilogy(b + 10, m / y[(t >= 100) & (t <= 200)].mean(), color=c, lw=2, label=n)
            w = t >= t[-1] - 200; print(title, what, n, f"factor e in {1 / np.polyfit(t[w], np.log(y[w]), 1)[0]:.0f}M")
        a.set_title(f"{title}: {what}", fontsize=10); a.spines[["top", "right"]].set_visible(False); a.grid(axis="y", color="#e1e0d9", lw=.6); a.axhline(1.5, color="#52514e", lw=1, ls=":")
for k, n in zip(runs[1][2], names):
    for i, what in ((1, "constraint"), (2, "metric")):
        t, y = low["shells", k][0], low["shells", k][i]; w = t >= t[-1] - 200; print("Roemer coarse", what, n, f"factor e in {1 / np.polyfit(t[w], np.log(y[w]), 1)[0]:.0f}M")
for a in ax[1]: a.set_xlabel("t (M)")
for a in ax[:, 0]: a.set_ylabel("over its mean of 100M to 200M")
ax[0, 0].legend(frameon=False, title="shell (hole to edge)", loc="upper left")
fig.savefig(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", "long.png"), dpi=140)
