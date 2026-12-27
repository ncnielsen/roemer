"""The rules of ../PLAN.md, section 14: judge_long.py RUNS_FOLDER [LONG_RUN]"""
import os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import begins
W = sys.argv[1]; name = sys.argv[2] if len(sys.argv) > 2 else "B_third_long"
S, C, T = (begins.spectre(os.path.join(W, n)) for n in (name, "B_coarse", "B_third"))
mean = lambda y, t, a, b: y[(t >= a) & (t <= b)].mean()
def growth(s, k, end):
    t, c = s["shells", k][:2]; return mean(c, t, end - 100, end) / mean(c, t, 100, 200) - 1
def rate(s):
    t, _, m = s["shells", "Outside"][:3]; w = t >= t[-1] - 200; return 1 / np.polyfit(t[w], np.log(m[w]), 1)[0]
end = S["shells", "Outside"][0][-1]
(t, c), (u, d) = S["shells", "Outside"][:2], T["shells", "Outside"][:2]
off = max(abs(mean(c, t, a, a + 100) / mean(d, u, a, a + 100) - 1) for a in (100, 900)) if end >= 1000 else float("nan")
print(f"{name} to {end:g}M. Control, level at 100M to 200M and 900M to 1000M against B_third: {off:.2e} ({'inside' if off <= .01 else 'OUTSIDE'} 1 %)")
g, p, r, r0 = growth(S, "Outside", end), growth(S, "Shell1", end), rate(S), rate(C)
print(f"g: {100 * g:+.1f} %: " + ("grows" if g >= .5 or end < 1499 else "holds" if g <= .01 else "unclear"))
print(f"r: factor e in {r:.0f}M, coarse {r0:.0f}M: " + ("kept" if 0 < r <= 2 * r0 else "falls with the grid"))
print(f"p: {100 * p:+.1f} % from 2.1M to 4.2M: " + ("at the hole too" if p >= .5 else "not at the hole"))
