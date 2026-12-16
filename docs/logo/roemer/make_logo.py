#!/usr/bin/env python3
"""Draw the Rømer logo as SVG: luminous lines in the site's palette (vector only; text as outlines from Noto Sans
SemiBold, OFL; the glow is layered strokes, so it renders the same everywhere, no SVG filters).

    python3 docs/logo/roemer/make_logo.py [OUT_DIR]

Writes roemer-logo.svg (square, on its night-blue tile), roemer-lockup.svg (horizontal, on a tile),
roemer-logo-light.svg and roemer-lockup-light.svg (for white backgrounds: the same lines, a softer glow),
roemer-mark.svg and roemer-mark-16.svg (the icon: the R on the grid).
Concept: the R is one continuous line of light whose leg runs at 45° like a light ray, resting on a coordinate grid
bent by a mass (general relativity); the ø's stroke is a beam of light, after Ole Rømer, who measured the speed of
light (1676). Palette: night blue, the site's blue (light), orange (the beam).
"""
import math, os, sys
from fontTools.ttLib import TTFont
from fontTools.pens.svgPathPen import SVGPathPen
from fontTools.pens.transformPen import TransformPen

NIGHT = "#0b1a2a"          # tile background (the site's navy, darker)
NAVY = "#13293d"
GLOW = "#2f8fd4"           # the site's blue, brightened for light
CORE = "#dff1ff"           # near-white core of a light line
GRIDC = "#3d8fcf"
ORANGE = "#e8832a"
ORANGE_CORE = "#ffd9b0"
FONT = "/usr/share/fonts/truetype/noto/NotoSans-SemiBold.ttf"

def glow(d, w, color, core, strength=1.0, cap="round"):
    """A line of light: wide faint halos under a bright thin core."""
    out = []
    for k, op in ((7.0, 0.05), (4.5, 0.09), (2.8, 0.18), (1.7, 0.35)):
        out.append(f'<path d="{d}" fill="none" stroke="{color}" stroke-width="{w * k:.2f}" stroke-opacity="{op * strength:.3f}" stroke-linecap="{cap}" stroke-linejoin="round"/>')
    out.append(f'<path d="{d}" fill="none" stroke="{color}" stroke-width="{w:.2f}" stroke-linecap="{cap}" stroke-linejoin="round"/>')
    out.append(f'<path d="{d}" fill="none" stroke="{core}" stroke-width="{w * 0.45:.2f}" stroke-linecap="{cap}" stroke-linejoin="round"/>')
    return "\n".join(out)

def grid_paths(cx, cy, w, h, n=10, depth=0.0):
    def P(u, v):
        persp = 0.62 + 0.38 * (v + 1) / 2
        z = depth * math.exp(-(u * u + (v * 1.2) ** 2) / 0.22)
        return cx + u * w / 2 * persp, cy + v * h / 2 + z
    ds = []
    for i in range(n + 1):
        t = -1 + 2 * i / n
        ds.append("M" + " L".join(f"{x:.2f},{y:.2f}" for x, y in (P(t, -1 + 2 * j / 40) for j in range(41))))
        ds.append("M" + " L".join(f"{x:.2f},{y:.2f}" for x, y in (P(-1 + 2 * j / 40, t) for j in range(41))))
    return " ".join(ds)

def grid(cx, cy, w, h, n, depth, sw, light):
    d = grid_paths(cx, cy, w, h, n, depth)
    if light:   # on white: plain blue lines, a faint halo
        return (f'<path d="{d}" fill="none" stroke="{GRIDC}" stroke-width="{sw * 3:.2f}" stroke-opacity="0.12"/>'
                f'<path d="{d}" fill="none" stroke="#1d5f8a" stroke-width="{sw:.2f}" stroke-opacity="0.85"/>')
    return (f'<path d="{d}" fill="none" stroke="{GRIDC}" stroke-width="{sw * 4:.2f}" stroke-opacity="0.08"/>'
            f'<path d="{d}" fill="none" stroke="{GRIDC}" stroke-width="{sw * 2:.2f}" stroke-opacity="0.18"/>'
            f'<path d="{d}" fill="none" stroke="{GRIDC}" stroke-width="{sw:.2f}" stroke-opacity="0.9"/>')

def R_paths(x, y, s):
    body = (f"M{x},{y + s} L{x},{y} L{x + s * 0.48},{y} "
            f"A{s * 0.2},{s * 0.2} 0 0 1 {x + s * 0.68},{y + s * 0.2} L{x + s * 0.68},{y + s * 0.26} "
            f"A{s * 0.2},{s * 0.2} 0 0 1 {x + s * 0.48},{y + s * 0.46} L{x},{y + s * 0.46}")
    leg = f"M{x + s * 0.22},{y + s * 0.46} L{x + s * 0.76},{y + s}"
    return body, leg

def R(x, y, s, w, light):
    body, leg = R_paths(x, y, s)
    if light:
        return (glow(body, w * 0.8, "#1d5f8a", "#1d5f8a", 0.35) + glow(leg, w * 0.8, ORANGE, "#d9731c", 0.35))  # solid on white (review 16 Dec: the hollow light lines were too pale)
    return glow(body, w, GLOW, CORE) + glow(leg, w, ORANGE, ORANGE_CORE)

def word_paths(text, x, y, size):
    f = TTFont(FONT); gs = f.getGlyphSet(); cmap = f.getBestCmap(); upm = f["head"].unitsPerEm; hmtx = f["hmtx"]
    sc = size / upm; ds = []; pen_x = 0; boxes = []
    for ch in text:
        g = cmap[ord(ch)]; pen = SVGPathPen(gs)
        gs[g].draw(TransformPen(pen, (sc, 0, 0, -sc, x + pen_x * sc, y)))
        ds.append(pen.getCommands()); adv = hmtx[g][0]
        boxes.append((x + pen_x * sc, x + (pen_x + adv) * sc)); pen_x += adv
    return " ".join(ds), pen_x * sc, boxes

def roemer_word(x, y, size, light):
    # the ø is the font's own letter, its stroke in the letter's colour, so it reads ø to everyone (review 16 Dec);
    # the beam of light runs along that stroke and beyond the bowl on both sides
    d, adv, boxes = word_paths("R\u00f8mer", x, y, size)
    fill = NAVY if light else "#f2f7fc"
    halo = "" if light else f'<path d="{d}" fill="none" stroke="{GLOW}" stroke-width="{size * 0.05:.2f}" stroke-opacity="0.25" stroke-linejoin="round"/>'
    text = halo + f'<path d="{d}" fill="{fill}"/>'
    ox0, ox1 = boxes[1]; ocx = (ox0 + ox1) / 2; ocy = y - size * 0.27; r = size * 0.44
    beam = f"M{ocx - r:.1f},{ocy + r * 1.08:.1f} L{ocx + r:.1f},{ocy - r * 1.08:.1f}"
    return text + glow(beam, size * 0.022, ORANGE, ORANGE_CORE, 0.6 if light else 0.9), adv

def doc(w, h, body, tile=True, rx=28):
    b = f'<rect width="{w}" height="{h}" rx="{rx}" fill="{NIGHT}"/>' if tile else ""
    return f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">{b}{body}</svg>\n'

def main():
    out = sys.argv[1] if len(sys.argv) > 1 else os.path.dirname(os.path.abspath(__file__))
    for suffix, light in (("", False), ("-light", True)):
        g = grid(200, 250, 330, 120, 10, 20, 1.4, light)
        r = R(150, 78, 175, 5.5, light)
        _, adv, _ = word_paths("R\u00f8mer", 0, 0, 76)
        t, _ = roemer_word(200 - adv / 2, 390, 76, light)
        open(f"{out}/roemer-logo{suffix}.svg", "w").write(doc(400, 430, g + r + t, tile=not light))
        g2 = grid(78, 82, 120, 44, 8, 8, 1.0, light)
        r2 = R(52, 22, 72, 2.8, light)
        t2, adv2 = roemer_word(160, 96, 64, light)
        open(f"{out}/roemer-lockup{suffix}.svg", "w").write(doc(int(160 + adv2 + 28), 128, g2 + r2 + t2, tile=not light, rx=20))
    g3 = grid(32, 44, 52, 20, 6, 4, 0.8, False)
    r3 = R(21, 11, 33, 2.2, False)
    open(f"{out}/roemer-mark.svg", "w").write(doc(64, 64, g3 + r3, rx=13))
    body, leg = R_paths(4.6, 2.6, 10.8)
    m16 = (f'<path d="{body}" fill="none" stroke="{CORE}" stroke-width="1.7" stroke-linecap="round" stroke-linejoin="round"/>'
           f'<path d="{leg}" fill="none" stroke="{ORANGE}" stroke-width="1.9" stroke-linecap="round"/>')
    open(f"{out}/roemer-mark-16.svg", "w").write(doc(16, 16, m16, rx=3))
    for old in ("roemer-logo-dark.svg", "roemer-lockup-dark.svg"):
        p = os.path.join(out, old)
        if os.path.exists(p):
            os.remove(p)

if __name__ == "__main__":
    main()
