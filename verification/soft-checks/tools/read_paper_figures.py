"""Numbers read off the vector figures of the papers' arXiv sources. Nothing of ours enters here.

usage: read_paper_figures.py PAPERS_DIR TMP_DIR OUT.json
PAPERS_DIR holds the unpacked arXiv sources as src_gr-qc_0610128 (Bruegmann et al. 2008), src_1104.4751
(Thierfelder, Bernuzzi & Bruegmann 2011) and src_gr-qc_0110047 (Font et al. 2002). Page units are converted with the
figures' own tick marks and frames (written below); needs ghostscript and pdftocairo."""
import sys, json, numpy as np
from eps_paths import paths
P, T, OUT = sys.argv[1:4]
MS = 4.925490947e-3                                   # one solar mass in ms (G = c = 1)

def line(p, a, A, b, B): return A + (p - a) * (B - A) / (b - a)
def curve(pp, idx, x, y):
    q = np.concatenate([pp[i][0] for i in idx]); q = q[np.argsort(q[:, 0], kind="stable")]
    return line(q[:, 0], *x), line(q[:, 1], *y)
def peaks(t, y, sign=1, lo=0.6, gap=0.3):
    """local extrema later than lo ms, more than gap ms apart"""
    r = []
    for i in range(1, len(y) - 1):
        w = abs(t - t[i]) < gap
        if t[i] > lo and t[i] < t[-1] - 0.05 and sign * y[i] == (sign * y[w]).max() and (not r or t[i] - r[-1][0] > gap / 2): r.append([round(float(t[i]), 4), round(float(y[i]), 4)])
    return r
out = {}
# Bruegmann et al. 2008, Fig. 7 (bottom): t_max(1/i) at r = 30; solid: fourth order, dashed: second order
pp = paths(P + "/src_gr-qc_0610128/MmaFigures/tMaxRad_BAMchi2_r30_mainPsi4.eps", T)
x, y = (49.33, 0.0, 142.39, 0.01), (183.85, 198.0, 42.66, 201.0)
xs, ys = curve(pp, [122, 123], x, y); xd, yd = curve(pp, [121], x, y)
out["bruegmann_tmax_r30"] = {"i": [72, 56, 48, 40, 32], "t": [round(float(v), 3) for v in list(np.interp([1/72, 1/56, 1/48], xs, ys)) + list(np.interp([1/40, 1/32], xd, yd))], "fourth_order_limit": round(float(ys[0]), 3), "second_order_limit": round(float(yd[0]), 3)}
# Font et al. 2002, Fig. 9: migration, 96^3 octant grid to 4.5 r_s; solid: ideal fluid
F = P + "/src_gr-qc_0110047/"
t, r = curve(paths(F + "rho_migration.eps", T), [95], (62.16, 0.0, 156.96, 1.0), (346.0, 0.0, 65.92, 1.0))
def mig(t, r): return {"t_half": round(float(np.interp(-0.5, -r[t < 0.5], t[t < 0.5])), 4), "min": peaks(t, r, -1, 0.3)[0], "maxima": peaks(t, r)}
out["font_migration"] = mig(t, r)
# Thierfelder et al. 2011, Fig. 5 (fig04.eps): migration, solid: ideal gas
B = P + "/src_1104.4751/"; X = (92.92, 0.0, 539.25)
t, r = curve(paths(B + "fig04.eps", T), [17, 18, 19, 20, 21], X + (5.0,), (614.58, 0.0, 294.41, 1.0))
out["thierfelder_migration"] = mig(t, r)
# Thierfelder et al. 2011, Fig. 7 (fig06.eps): collapse, central density and lapse over their initial values
pp = paths(B + "fig06.eps", T)
t, r = curve(pp, [15, 16], X + (0.5,), (409.83, 0.0, 262.42, 3.0)); u, a = curve(pp, [30, 31], X + (0.5,), (614.58, 0.0, 467.17, 1.0))
out["thierfelder_collapse"] = {"rho_ratio_at_0.23ms": round(float(np.interp(0.23, t, r)), 3), "rho_ratio_max": round(float(r.max()), 3), "lapse_ratio_at_0.23ms": round(float(np.interp(0.23, u, a)), 3)}
# Font et al. 2002, Fig. 12: horizon mass (gravitational mass of the star 1.447)
t, m = curve(paths(F + "horizon_mass.eps", T), [110], (62.16, 0.2, 465.6, 0.3), (10.0, 1.6, 346.0, 1.15))
out["font_horizon_mass"] = {"t": t.round(4).tolist(), "m": m.round(4).tolist()}
# Font et al. 2002, Fig. 3: the stable star, coupled, 32^3 / 64^3 / 96^3 to 1.7 r_s
pp = paths(F + "rho_maxN1.0.eps", T); X, Y = (75.16, 0.0, 478.36, 7.0), (346.0, 0.95, 10.0, 1.05); d = {}
for n, idx in ((32, [142, 143, 144]), (64, [145, 146, 147, 148]), (96, [149, 150, 151])):
    t, r = curve(pp, idx, X, Y); e = {"h": round(1.7 * 8.125 / n, 4)}
    for tm in (0.0985, 0.5, 1.0, 2.0, 4.9): e[f"max_dev_to_{tm}ms"] = round(float(abs(r[t <= tm] - 1).max()), 5)
    for lo, hi in ((0.0, 1.4), (2.0, 3.4), (3.5, 4.9)):
        g = np.linspace(lo, hi, 800); e[f"mean_{lo}_{hi}ms"] = round(float(np.interp(g, t, r).mean()), 5)
    d[f"{n}^3"] = e
out["font_stable_star"] = d
# Thierfelder et al. 2011, Fig. 8 (fig07.eps), inset: irreducible mass over the ADM mass
t, m = curve(paths(B + "fig07.eps", T), [36], (334.83, 0.2, 463.83, 0.4), (489.25, 0.99, 417.25, 1.0))
out["thierfelder_horizon_mass"] = {"max_ratio": round(float(m.max()), 5), "last_ratio": round(float(m[-1]), 5)}
json.dump(out, open(OUT, "w"), indent=1); print(json.dumps(out))
