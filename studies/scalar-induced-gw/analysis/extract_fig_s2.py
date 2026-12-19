"""Numbers of Fig. S2 of arXiv:2612.13329 (Ning, Zeng, Cai & Wang 2026), from the vector curves of the paper's PDF.

    pdftocairo -svg -f 12 -l 12 2612.13329.pdf S2.svg
    python extract_fig_s2.py S2.svg > ../reference/fig_s2.csv

Axes from the tick marks: x = 0.1 and 1 at 139.686904 and 321.841784 (the second panel 378.604578 further right),
y = 1e-14 and 1 at 47.72754 and 322.687433. The shells lie at k/k_star = m/20, which checks the calibration.
"""
import math
import re
import sys

CURVES = {"44.7052%": "N256", "62.35199%": "N512", "61.959839%": "N1024", "rgb(0%, 0%, 0%)": "semi_analytic"}
X01, X1, DX, Y0, Y1 = 139.686904, 321.841784, 378.604578, 47.72754, 322.687433

print("# Fig. S2 of arXiv:2612.13329, read from the PDF's vector curves; Omega_GW/A_zeta^2 at k_star*tau = 40 pi")
print("a_zeta,curve,k_over_kstar,omega_over_a2")
worst = 0.0
for m in re.finditer(r"<path[^>]*?/>", open(sys.argv[1]).read()):
    t = m.group(0)
    if 'fill="none"' not in t:
        continue
    d = [(float(a), float(b)) for a, b in re.findall(r"[ML] (\S+) (\S+)", re.search(r' d="([^"]*)"', t).group(1))]
    if len(d) < 60:
        continue
    panel = 0 if d[0][0] < 300 else 1 if d[0][0] < 700 else 2
    if d[0][0] > 365 and d[0][0] < 400:
        panel = 1
    if panel == 2:
        continue
    name = next(v for k, v in CURVES.items() if k in re.search(r'stroke="([^"]*)"', t).group(1))
    seen = {}
    for x, y in d:
        k = 10 ** (-1 + (x - panel * DX - X01) / (X1 - X01))
        w = 10 ** (-14 + 14 * (y - Y0) / (Y1 - Y0))
        if name == "semi_analytic":
            print(f"{['1e-6', '1e-3'][panel]},{name},{k:.5f},{w:.5e}")
            continue
        s = round(20 * k)
        off = abs(k / (s / 20) - 1)
        if off < 1e-3:  # the other points are the PDF's smoothing between shells
            worst = max(worst, off)
            seen.setdefault(s, w)
    for s, w in sorted(seen.items()):
        print(f"{['1e-6', '1e-3'][panel]},{name},{s / 20:.2f},{w:.5e}")
print(f"worst offset of a shell from m/20: {worst:.1e}", file=sys.stderr)
