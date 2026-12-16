#!/usr/bin/env python3
"""Draw the logos of Roemer (an R whose leg is a ray of light) and of Numerical Solution (an N whose diagonal is the same
ray). Plain shapes only, so one drawing works at every size; names as outlines from Inter Display SemiBold (OFL).

    python3 docs/logo/ray/make_logo.py        writes roemer/ and ns/ beside this file (needs fontTools, Pillow, Chrome)
"""
import math, os, subprocess, tempfile
from fontTools.ttLib import TTFont
from fontTools.pens.svgPathPen import SVGPathPen
from fontTools.pens.transformPen import TransformPen
from PIL import Image

NAVY, ORANGE, WHITE, NIGHT, GRID = '#13293d', '#e8832a', '#ffffff', '#0d1f2d', '#3d8fcf'
FONT = TTFont('/usr/share/fonts/opentype/inter/InterDisplay-SemiBold.otf')
HERE = os.path.dirname(os.path.abspath(__file__))

def R(ink, ray=ORANGE):
    """Roemer's mark on a 100 x 100 field."""
    return (f'<path d="M26.5 87V19.5H50.5A18 18 0 0 1 50.5 55.5H26.5" fill="none" stroke="{ink}" stroke-width="13"/>'
            f'<path d="M45.2 66H63.6L84.6 87H66.2Z" fill="{ray}"/>')

def N(ink, ray=ORANGE):
    """The company's mark on a 100 x 100 field."""
    return (f'<path d="M25.5 87V30M74.5 13V70" stroke="{ink}" stroke-width="13" fill="none"/>'
            f'<path d="M19 13H37L81 87H63Z" fill="{ray}"/>')

def text(t, x, y, size, fill, track=-0.01):
    """The outline of `t` with its baseline at (x, y); also where it ends."""
    glyphs, cmap, up = FONT.getGlyphSet(), FONT.getBestCmap(), FONT['head'].unitsPerEm
    k, out = size / up, []
    for ch in t:
        g, p = cmap[ord(ch)], SVGPathPen(glyphs, lambda v: f'{v:.2f}')
        glyphs[g].draw(TransformPen(p, (k, 0, 0, -k, x, y)))
        out.append(p.getCommands())
        x += (FONT['hmtx'][g][0] + track * up) * k
    return f'<path d="{"".join(out)}" fill="{fill}"/>', x

def grid(w, h, cx, top, depth, width, opacity):
    """A coordinate grid in perspective, bent by a mass: a background for large pictures only."""
    P = lambda u, v: (cx + u * w * (.55 + .55 * v), top + (h - top) * v + depth * math.exp(-((u * 2.3) ** 2 + ((v - .45) * 2.4) ** 2)))
    line = lambda pts: 'M' + ' '.join('%.1f %.1f' % q for q in pts)
    d = ''.join(line(P(-1.5 + i / 8, j / 30) for j in range(31)) for i in range(25))
    d += ''.join(line(P(-1.5 + j / 30, (i / 12) ** 1.25) for j in range(91)) for i in range(13))
    return f'<path d="{d}" fill="none" stroke="{GRID}" stroke-width="{width}" stroke-opacity="{opacity}"/>'

def svg(w, h, label, body):
    return f'<svg xmlns="http://www.w3.org/2000/svg" width="{w:g}" height="{h:g}" viewBox="0 0 {w:g} {h:g}" role="img" aria-label="{label}">{body}</svg>\n'

def place(mark, x, y, s, ink): return f'<g transform="translate({x:g} {y:g}) scale({s:g})">{mark(ink)}</g>'
def tile(w, h, r, c=NAVY): return f'<rect width="{w:g}" height="{h:g}" rx="{r:g}" fill="{c}"/>'

def icon(mark, size, scale, label, radius=.2):
    o = size * (1 - scale) / 2
    return svg(size, size, label, tile(size, size, size * radius) + place(mark, o, o, size * scale / 100, WHITE))

def lockup(mark, lines, label, w, h, ink, background):
    """Mark and name side by side, centred; on a tile if `background`."""
    size = h * (.50 if len(lines) == 1 else .32)
    m = size * .98 if len(lines) == 1 else h * .68     # the mark: as high as the capitals, or as both lines
    ends = [text(t, 0, 0, size, ink)[1] for t in lines]
    gap = .12 * m
    x0 = (w - (.67 * m + gap + m * .16 + max(ends))) / 2 - .19 * m
    y1 = h / 2 + .364 * size if len(lines) == 1 else h / 2 - .14 * size
    body = place(mark, x0, (y1 - .87 * m) if len(lines) == 1 else h / 2 - m / 2, m / 100, ink)
    for i, t in enumerate(lines):
        body += text(t, x0 + m + gap, y1 + i * 1.12 * size, size, ink)[0]
    return svg(w, h, label, (tile(w, h, h * .16) if background else '') + body)

def stacked(mark, name, label, w, h, ink, background):
    size = w * .17 if len(name) < 10 else w * .105
    end = text(name, 0, 0, size, ink)[1]; m = w * .6
    body = place(mark, (w - m) / 2 - .02 * m, h * .06, m / 100, ink) + text(name, (w - end) / 2, h * .9, size, ink)[0]
    return svg(w, h, label, (tile(w, h, w * .08) if background else '') + body)

def hero(mark, label, w=350, h=265):
    return svg(w, h, label, grid(w, h, w / 2, h * .62, 24, .9, .6) + place(mark, w / 2 - 92, -6, 1.84, WHITE))

def social(mark, name, line, label):
    body = tile(1280, 640, 0, NIGHT) + grid(1280, 640, 640, 385, 62, 1.3, .5) + place(mark, 150 if len(name) < 10 else 90, 120, 1.9, WHITE)
    x = 385 if len(name) < 10 else 320
    return svg(1280, 640, label, body + text(name, x, 258, 118 if len(name) < 10 else 100, WHITE)[0] + text(line, x + 5, 312, 27, '#c9dcea', 0)[0])

def render(source, out, size):
    """PNG of an SVG through Chrome, drawn large and scaled down."""
    w, h = size; k = max(1, math.ceil(512 / w))
    with tempfile.TemporaryDirectory() as t:
        page, shot = f'{t}/p.html', f'{t}/s.png'
        open(page, 'w').write(f'<body style="margin:0;background:transparent"><img src="file://{source}" style="display:block;width:{w * k}px;height:{h * k}px">')
        subprocess.run(['google-chrome', '--headless', '--disable-gpu', '--hide-scrollbars', '--default-background-color=00000000', f'--window-size={w * k},{max(h * k, 200)}', f'--screenshot={shot}', f'file://{page}'], check=True, capture_output=True)
        im = Image.open(shot).convert('RGBA').crop((0, 0, w * k, h * k))
        (im.resize((w, h), Image.LANCZOS) if k > 1 else im).save(out, optimize=True)

def write(folder, stem, mark, name, lines, logo, sizes, line):
    def put(suffix, content): open(f'{HERE}/{folder}/{stem}-{suffix}.svg', 'w').write(content)
    put('mark', icon(mark, 64, .84, name)); put('mark-16', icon(mark, 16, .98, name, .17)); put('mark-square', icon(mark, 512, .74, name, 0))
    put('mark-light', svg(100, 100, name, mark(NAVY))); put('mark-dark', svg(100, 100, name, mark(WHITE))); put('mark-mono', svg(100, 100, name, mark('#000000', '#000000')))
    for s, ink, bg in (('', WHITE, True), ('-light', NAVY, False), ('-dark', WHITE, False)):
        if sizes: put('lockup' + s, lockup(mark, lines, name, *sizes, ink, bg))
        put('logo' + s, logo(ink, bg))
    put('hero', hero(mark, name)); put('social', social(mark, name, line, name))
    f = f'{HERE}/{folder}/{stem}-'
    for s in (16, 32, 48, 180, 192, 512): render(f + ('mark-16.svg' if s <= 32 else 'mark.svg'), f'{f}mark-{s}.png', (s, s))
    render(f + 'mark-square.svg', f + 'avatar-512.png', (512, 512)); render(f + 'social.svg', f + 'social.png', (1280, 640))
    ims = [Image.open(f'{f}mark-{s}.png') for s in (16, 32, 48)]
    ims[2].save(f + 'mark.ico', format='ICO', append_images=ims[:2], sizes=[(16, 16), (32, 32), (48, 48)])

if __name__ == '__main__':
    write('roemer', 'roemer', R, 'Roemer', ['Roemer'], lambda ink, bg: stacked(R, 'Roemer', 'Roemer', 400, 430, ink, bg), (395, 128), 'Numerical relativity on hardware anyone can buy')
    two = ['Numerical', 'Solution']
    write('ns', 'ns', N, 'Numerical Solution', two, lambda ink, bg: lockup(N, two, 'Numerical Solution', 605, 250, ink, bg), None, 'Open tools for simulating spacetime')
    for s, ink in (('', WHITE), ('-light', NAVY)): open(f'{HERE}/ns/ns-header{s}.svg', 'w').write(svg(100, 100, 'Numerical Solution', N(ink)))
