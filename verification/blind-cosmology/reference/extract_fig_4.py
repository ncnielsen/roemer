"""The points of Fig. 4 of arXiv:2612.13329 (Ning, Zeng, Cai & Wang 2026), from the vector graphics of the paper's PDF.

    pdftocairo -svg -f 4 -l 4 2612.13329.pdf p4.svg
    python3 extract_fig_4.py p4.svg > fig_4.csv

Each point is a marker with a position of its own: circles (blue) are R_p, Eq. 6, squares (orange) R_E, Eq. 8.
Axes from the tick marks of the same page: A_zeta = 1e-6 and 1e-2 at x = 67.534 and 422.993; ratio 0.4 and 1.0 at y = 60.846 and 322.605.
Two checks: the amplitudes must be round numbers, and the values must round to those the text prints (0.54, 0.40; 0.84, 0.78)."""
import re, sys

SCALE, X0, Y0 = 0.52774, 54.0, 236.361      # the figure's own transformation on the page
X6, X2, Y04, Y1 = 67.534, 422.993, 60.846, 322.605
AMPLITUDES = [1e-6, 1e-5, 1e-4, 5e-4, 1e-3, 2e-3, 4e-3, 6e-3, 8e-3, 1e-2, 1.25e-2, 1.5e-2]
COLOURS = {"0%, 44.7052%, 69.802856%": "R_p", "90.194702%, 62.35199%, 0%": "R_E"}

points = {"R_p": {}, "R_E": {}}
for m in re.finditer(r"<path[^>]*?/>", open(sys.argv[1]).read()):
    colour, place = re.search(r'fill="rgb\(([^)]*)\)"', m[0]), re.search(r"matrix\(0\.52774, 0, 0, -0\.52774, ([\d.]+), ([\d.]+)\)", m[0])
    if not colour or not place or colour[1] not in COLOURS or not 55 < float(place[1]) < 300: continue      # (at 54: the legend; from 317 on: Fig. 5)
    x, y = (float(place[1]) - X0) / SCALE, (Y0 - float(place[2])) / SCALE
    a, value = 10 ** (-6 + 4 * (x - X6) / (X2 - X6)), 0.4 + 0.6 * (y - Y04) / (Y1 - Y04)
    near = min(AMPLITUDES, key=lambda b: abs(a / b - 1)); assert abs(a / near - 1) < 2e-4, a
    points[COLOURS[colour[1]]][near] = value
assert all(sorted(p) == AMPLITUDES for p in points.values()), points
for name, a, printed in (("R_p", 1e-2, 0.54), ("R_p", 1.5e-2, 0.40), ("R_E", 1e-2, 0.84), ("R_E", 1.5e-2, 0.78)): assert round(points[name][a], 2) == printed, (name, a)
print("# Fig. 4 of arXiv:2612.13329 (N = 512), read from the PDF's vector graphics by extract_fig_4.py\na_zeta,R_p,R_E")
for a in AMPLITUDES: print(f"{a:g},{points['R_p'][a]:.4f},{points['R_E'][a]:.4f}")
