#!/usr/bin/env python3
"""Draw the Rømer logo as SVG (vector only; text converted to outlines from Noto Sans SemiBold, OFL).

    python3 docs/logo/roemer/make_logo.py [OUT_DIR]

Writes roemer-logo-{light,dark}.svg (the R over the warped grid, "Rømer" below), roemer-lockup-{light,dark}.svg
(horizontal: icon + word) and roemer-mark{,-16}.svg (the icon alone, for favicons and docs.rs).
Concept: the R is drawn as straight light paths (light-cone diagonals) resting on a coordinate grid bent by a mass
(general relativity); the ø's stroke is a beam of light, after Ole Rømer, who measured the speed of light (1676).
Colours: the site's navy, blue and orange (orange = light, as in the other logos).
"""
import math, os, sys
from fontTools.ttLib import TTFont
from fontTools.pens.svgPathPen import SVGPathPen
from fontTools.pens.transformPen import TransformPen

NAVY, BLUE, ORANGE, PALE = "#13293d", "#1d5f8a", "#e8832a", "#9fc0d8"
FONT = "/usr/share/fonts/truetype/noto/NotoSans-SemiBold.ttf"

def grid(cx, cy, w, h, n=10, depth=0.0, col=BLUE, sw=1.4, op=1.0):
    """A square coordinate grid seen in perspective, with a dip (a mass) at its centre."""
    def P(u, v):  # u, v in [-1, 1]; v = -1 far, +1 near
        persp = 0.62 + 0.38 * (v + 1) / 2          # far edge narrower
        z = depth * math.exp(-(u * u + (v * 1.2) ** 2) / 0.22)
        return cx + u * w / 2 * persp, cy + v * h / 2 + z
    out = []
    for i in range(n + 1):
        t = -1 + 2 * i / n
        a = " L".join(f"{x:.2f},{y:.2f}" for x, y in (P(t, -1 + 2 * j / 40) for j in range(41)))
        b = " L".join(f"{x:.2f},{y:.2f}" for x, y in (P(-1 + 2 * j / 40, t) for j in range(41)))
        out.append(f'<path d="M{a}" fill="none" stroke="{col}" stroke-width="{sw}" stroke-opacity="{op}"/>')
        out.append(f'<path d="M{b}" fill="none" stroke="{col}" stroke-width="{sw}" stroke-opacity="{op}"/>')
    return "\n".join(out)

def R_mark(x, y, s, line, core=None, sw=None):
    """The R as one continuous light path: stem, angular bowl with one rounded corner, and a 45° leg (a light ray)."""
    sw = sw or s * 0.075
    # stem from bottom to top, top bar, rounded corner, down to the waist, back to the stem; then the leg at 45°
    d = (f"M{x},{y + s} L{x},{y} L{x + s * 0.48},{y} "
         f"A{s * 0.2},{s * 0.2} 0 0 1 {x + s * 0.68},{y + s * 0.2} L{x + s * 0.68},{y + s * 0.26} "
         f"A{s * 0.2},{s * 0.2} 0 0 1 {x + s * 0.48},{y + s * 0.46} L{x},{y + s * 0.46} "
         f"M{x + s * 0.22},{y + s * 0.46} L{x + s * 0.76},{y + s}")
    body, leg = d.split(" M")
    leg = "M" + leg
    out = f'<path d="{body}" fill="none" stroke="{line}" stroke-width="{sw:.2f}" stroke-linecap="round" stroke-linejoin="round"/>'
    if core:
        out += f'<path d="{body}" fill="none" stroke="{core}" stroke-width="{sw * 0.28:.2f}" stroke-linecap="round" stroke-linejoin="round"/>'
    # the leg, at 45° like a light ray, carries the light's colour in its core
    out += f'<path d="{leg}" fill="none" stroke="{line}" stroke-width="{sw:.2f}" stroke-linecap="round"/>'
    out += f'<path d="{leg}" fill="none" stroke="{ORANGE}" stroke-width="{sw * (0.42 if core else 0.34):.2f}" stroke-linecap="round"/>'
    return out

def word(text, x, y, size, fill):
    """Text as outlines; returns (svg, advance, positions of each glyph's box) so the ø's beam can be placed."""
    f = TTFont(FONT); gs = f.getGlyphSet(); cmap = f.getBestCmap(); upm = f["head"].unitsPerEm
    hmtx = f["hmtx"]; sc = size / upm; out = []; pen_x = 0; boxes = []
    for ch in text:
        g = cmap[ord(ch)]
        pen = SVGPathPen(gs)
        gs[g].draw(TransformPen(pen, (sc, 0, 0, -sc, x + pen_x * sc, y)))
        out.append(f'<path d="{pen.getCommands()}" fill="{fill}"/>')
        adv = hmtx[g][0]
        boxes.append((x + pen_x * sc, x + (pen_x + adv) * sc))
        pen_x += adv
    return "\n".join(out), pen_x * sc, boxes

def roemer_word(x, y, size, fill):
    """'Rømer' with the ø drawn as an o plus an orange beam of light (a glowing line with a bright core)."""
    svg, adv, boxes = word("Romer", x, y, size, fill)
    ox0, ox1 = boxes[1]; ocx = (ox0 + ox1) / 2; ocy = y - size * 0.27; r = size * 0.36
    beam = (f'<line x1="{ocx - r * 0.95:.1f}" y1="{ocy + r * 1.05:.1f}" x2="{ocx + r * 0.95:.1f}" y2="{ocy - r * 1.05:.1f}" '
            f'stroke="{ORANGE}" stroke-width="{size * 0.11:.1f}" stroke-linecap="round" stroke-opacity="0.35"/>'
            f'<line x1="{ocx - r * 0.95:.1f}" y1="{ocy + r * 1.05:.1f}" x2="{ocx + r * 0.95:.1f}" y2="{ocy - r * 1.05:.1f}" '
            f'stroke="{ORANGE}" stroke-width="{size * 0.055:.1f}" stroke-linecap="round"/>')
    return svg + beam, adv

def doc(w, h, body, bg=None):
    b = f'<rect width="{w}" height="{h}" fill="{bg}"/>' if bg else ""
    return f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">{b}{body}</svg>\n'

def main():
    out = sys.argv[1] if len(sys.argv) > 1 else os.path.dirname(os.path.abspath(__file__))
    for theme, fg, gridc, core in (("light", NAVY, BLUE, PALE), ("dark", "#eef3f8", "#5d9cc8", BLUE)):
        # full logo (square)
        g = grid(200, 255, 330, 120, depth=20, col=gridc, op=0.75)
        r = R_mark(145, 90, 175, fg, core)
        t, adv = roemer_word(0, 0, 76, fg)
        tx = 200 - adv / 2
        t, _ = roemer_word(tx, 385, 76, fg)
        open(f"{out}/roemer-logo-{theme}.svg", "w").write(doc(400, 420, g + r + t))
        # horizontal lockup
        g2 = grid(70, 78, 120, 44, n=8, depth=8, col=gridc, sw=1.1, op=0.75)
        r2 = R_mark(43, 18, 72, fg, core)
        t2, adv2 = roemer_word(150, 92, 64, fg)
        open(f"{out}/roemer-lockup-{theme}.svg", "w").write(doc(int(150 + adv2 + 20), 120, g2 + r2 + t2))
    # icon (works on light and dark: navy tile)
    tile = f'<rect x="2" y="2" width="60" height="60" rx="12" fill="{NAVY}"/>'
    g3 = grid(32, 44, 52, 20, n=6, depth=4, col="#5d9cc8", sw=0.9, op=0.9)
    r3 = R_mark(20, 10, 34, "#eef3f8", None, sw=3.4)
    open(f"{out}/roemer-mark.svg", "w").write(doc(64, 64, tile + g3 + r3))
    tile16 = f'<rect width="16" height="16" rx="3" fill="{NAVY}"/>'
    open(f"{out}/roemer-mark-16.svg", "w").write(doc(16, 16, tile16 + R_mark(4.5, 2.5, 11, "#eef3f8", None, sw=1.8)))

if __name__ == "__main__":
    main()
