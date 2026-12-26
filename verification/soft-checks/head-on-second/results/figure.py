"""Figure of the second judgement: figure.py OUT.png . The numbers are those of verdict.txt, after_the_verdict.txt and horizon_level/."""
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

fig, (a, b) = plt.subplots(1, 2, figsize=(11, 4.2), constrained_layout=True)
names = ["Ψ₄, spheres 25–45", "Ψ₄, spheres 40–60", "news from r = 40,\nl = 2 only", "news from r = 60,\nl = 2 only", "news from r = 60,\nl = 2 to 4 (judged)"]
fine, coarse = [1.0515, 1.0502, 1.0696 + .0022, 1.0397 + .0036, 1.3564], [None, None, 1.0489 + .0031, 1.0380 + .0113, 1.8700]
y = range(len(names))
a.axvspan(0.97, 1.03, color="#cfe3cf", lw=0, label="allowed: 3 %")
a.axvline(1, color="0.35", lw=1)
a.plot(fine, y, "o", color="#1f5fa8", ms=8, label="fine run (hole: 16 cells a mass)")
a.plot([c for c in coarse if c], [i for i in y if coarse[i]], "s", mfc="none", color="#c4591a", ms=8, label="1.25 times coarser")
a.set_yticks(list(y), names)
a.invert_yaxis()
a.set_xlabel("radiated energy / published value")
a.set_title("The wave itself (l = 2) carries 4 to 7 % too much;\nthe judged sum also contains noise", fontsize=10)
a.legend(fontsize=8, loc="upper right")
cells, err = [5.33, 10.67], [3.3e-4, 1.7e-5]
b.semilogy(cells, err, "o-", color="#1f5fa8", label="hole of known mass, error of the reading")
b.axvline(2.7, color="#c4591a", lw=2, label="cells used for the final hole here:\nno horizon found, even for the known hole")
b.set_xlim(0, 12)
b.set_xlabel("grid cells to the radius of the horizon")
b.set_ylabel("error of the mass read")
b.set_title("The final hole was read on too coarse a level", fontsize=10)
b.legend(fontsize=8)
fig.savefig(sys.argv[1], dpi=140)
