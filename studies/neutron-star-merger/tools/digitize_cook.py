import os
"""Digitize Cook et al. 2023 (arXiv:2311.04989) Fig. 19 (page 18 rendered at 200 dpi): amplitude |Rh22|/M (top panel),
M omega22 (middle panel), and the merger lines. Approximate (pixel accuracy ~0.018 ms in x)."""
import matplotlib.image as mi, numpy as np, json
D = os.environ.get("BNS_DATA", "results") + "/"  # folder with the runs' outputs n64.h5, n96.h5, n128.h5; figures go to D/fig
im = mi.imread(D + "pages/cook-18.png")[:, :, :3]
X0, SX = 485 - 2.5 * (1469 - 485) / 17.5, (1469 - 485) / 17.5      # px of t-r*=0, px per ms
xms = lambda c: (c - X0) / SX
cols = {"GRA_N64": (0.12, 0.47, 0.71), "BAM_WENOZ": (1.0, 0.5, 0.05), "BAM_EFL": (0.17, 0.63, 0.17)}
mlines = {"GRA_N64": 754, "BAM_WENOZ": 784.5, "BAM_EFL": 821, "GRA_N96": 774, "GRA_N128": 779}
out = {"merger_ms": {k: xms(v) for k, v in mlines.items()}, "curves": {}}
for name, c in cols.items():
    m = np.abs(im - np.array(c)).max(axis=2) < 0.18
    xs, amp, xf, fr = [], [], [], []
    for col in range(292, 1523):
        if any(abs(col - v) <= 3 for v in mlines.values()):
            continue
        rows = np.where(m[194:315, col])[0]
        if len(rows):
            r = rows[0]; run = rows[rows < r + 6]
            xs.append(xms(col)); amp.append(0.2 * (315.5 - (run.mean() + 194)) / 95.75)
        lo = 640 if col < 760 else 486
        rows = np.where(m[lo:723, col])[0]
        if len(rows):
            # the curve: the topmost run of pixels
            r = rows[0]; run = rows[rows < r + 6]
            xf.append(xms(col)); fr.append(0.2 * (724 - (run.mean() + lo)) / 80.5)
    out["curves"][name] = {"amp_ms": xs, "amp": amp, "freq_ms": xf, "Momega": fr}
json.dump(out, open(D + "cook_fig19_digitized.json", "w"))
print(json.dumps(out["merger_ms"], indent=1))
for name in cols:
    cu = out["curves"][name]; x = np.array(cu["amp_ms"]); a = np.array(cu["amp"])
    k = (x > 6) & (x < 9); i = np.argmax(np.where(k, a, 0)); print(name, "amp peak", x[i], a[i])
    xf = np.array(cu["freq_ms"]); fr = np.array(cu["Momega"]); t0 = out["merger_ms"][name]
    j = np.argmin(abs(xf - t0)); print("   Momega near merger line", xf[j], fr[max(j-3,0):j+4])
    j = np.argmin(abs(xf - 2.0)); print("   Momega at 2 ms", fr[j])
