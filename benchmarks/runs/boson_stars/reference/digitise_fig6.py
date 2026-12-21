#!/usr/bin/env python3
"""Read Helfer et al. 2021 (arXiv:2108.11995v1), Fig. 6 lower panel (solitonic stars), from the figure's own SVG
(helfer2021_fig6_erad.svg, from the paper's HTML version): the plotted points' coordinates, not a picture of them.
Each marker's error bar is drawn as two vertical segments starting at the point, so their common start is the point.
Axes: x from the frame (848 → d/M = 10, 6968 → 40); y from the major ticks 412, 842.234, 1272.47, 1702.1, 2132.33
(5.5, 6.0, 6.5, 7.0, 7.5 × 10⁻⁴), all in the SVG's own units. Prints d/M, E_rad/M, and the error bar's ends."""
import re, sys, os
s = open(os.path.join(os.path.dirname(__file__), "helfer2021_fig6_erad.svg")).read()
paths = re.findall(r'stroke="(#[0-9a-f]+)" d="M([\d.]+) ([\d.]+)V([\d.]+)"', s)
ticks = [412.0, 842.234, 1272.47, 1702.1, 2132.33]
a = (ticks[-1] - ticks[0]) / 2.0e-4            # SVG units per unit of E_rad/M
def e(y): return 5.5e-4 + (y - ticks[0]) / a
def d(x): return 10 + (x - 848.0) * 30.0 / (6968.0 - 848.0)
# the ticks are evenly spaced to this precision, which bounds the reading: largest deviation from a straight line
dev = max(abs(t - (ticks[0] + i * (ticks[-1] - ticks[0]) / 4)) for i, t in enumerate(ticks)) / a
pts = {}
for col, x, y0, y1 in paths:
    x, y0, y1 = float(x), float(y0), float(y1)
    if y0 > 2554:                               # upper panel
        continue
    pts.setdefault((col, x, y0), []).append(y1)
print(f"# reading uncertainty (tick spacing's departure from even): {dev:.2e} (relative to 6.3e-4: {dev/6.3e-4:.2%})")
print("# series, d/M, E_rad/M, bar low, bar high, bar half-width relative")
for (col, x, y0), ends in sorted(pts.items()):
    if len(ends) != 2 or not min(ends) < y0 < max(ends):    # a frame line or a tick, not an error bar
        continue
    name = "+soli (adjusted)" if col == "#ff0000" else "soli (plain)"
    lo, hi = e(min(ends)), e(max(ends))
    print(f"{name}, {d(x):.2f}, {e(y0):.4e}, {lo:.4e}, {hi:.4e}, {(hi-lo)/2/e(y0):.2%}")
