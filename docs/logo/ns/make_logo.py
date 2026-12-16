#!/usr/bin/env python3
"""Draw the Numerical Solution (NS) logo as SVG, in the same family as the Rømer logo (luminous lines, the site's
palette, a warped grid), but told apart by its light: one long ray along the N's diagonal that runs on past the S.

    python3 docs/logo/ns/make_logo.py [OUT_DIR]

Writes ns-logo.svg (horizontal with the name, on the night tile), ns-logo-light.svg (for white backgrounds),
ns-mark.svg (the monogram on its tile), ns-mark-16.svg, and ns-header.svg / ns-header-light.svg (small, no tile,
for the site's header).
"""
import importlib.util, os, sys
here = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("rl", os.path.join(here, "..", "roemer", "make_logo.py"))
rl = importlib.util.module_from_spec(spec); spec.loader.exec_module(rl)
glow, grid, word_paths, doc = rl.glow, rl.grid, rl.word_paths, rl.doc
GLOW, CORE, ORANGE, ORANGE_CORE, NAVY = rl.GLOW, rl.CORE, rl.ORANGE, rl.ORANGE_CORE, rl.NAVY

def ns_paths(x, y, s):
    """N and S as one figure: the N has both stems and its diagonal is the ray of light; the S's lower end runs
    into the N's right stem, so the letters connect (review 16 Dec: without the right stem the N read as an I).
    Returns (letters, ray)."""
    w = s * 0.5
    rx, ry = s * 0.27, s * 0.25
    xr = x + w                                       # the N's right stem
    cx = xr + rx * 1.05 + s * 0.07                   # the S's centre line, clear of the stem
    stem = cx - rx                                   # the upper bowl's leftmost point
    end = cx - rx * 0.86                             # where the lower bowl ends
    letters = (f"M{x},{y + s} L{x},{y} "             # the N's left stem
               f"M{xr:.2f},{y + s} L{xr:.2f},{y} "   # the N's right stem
               f"M{stem:.2f},{y + s * 0.25} "
               f"A{rx:.2f},{ry:.2f} 0 0 1 {cx:.2f},{y:.2f} "                    # over the top of the upper bowl
               f"A{rx:.2f},{ry:.2f} 0 0 1 {cx + rx * 0.86:.2f},{y + s * 0.12:.2f} "  # to the S's upper terminal
               f"M{stem:.2f},{y + s * 0.25} A{rx:.2f},{ry:.2f} 0 0 0 {cx:.2f},{y + s * 0.5:.2f} "  # the spine
               f"A{rx:.2f},{ry:.2f} 0 1 1 {end:.2f},{y + s * 0.88:.2f} "        # the lower bowl
               f"L{xr:.2f},{y + s * 0.93:.2f}")                                  # into the N's right stem
    ray = f"M{x},{y} L{x + w * 1.42:.2f},{y + s * 1.42:.2f}"
    return letters, ray

def ns_mark(x, y, s, w, light, strength=1.0):
    letters, ray = ns_paths(x, y, s)
    if light:
        return glow(letters, w * 0.8, "#1d5f8a", "#1d5f8a", 0.35) + glow(ray, w * 0.75, ORANGE, "#d9731c", 0.35)  # solid on white
    halo = (f'<path d="{letters}" fill="none" stroke="{GLOW}" stroke-width="{w * 11:.2f}" stroke-opacity="{0.035 * strength:.3f}" stroke-linecap="round" stroke-linejoin="round"/>'
            f'<path d="{ray}" fill="none" stroke="{ORANGE}" stroke-width="{w * 11:.2f}" stroke-opacity="{0.05 * strength:.3f}" stroke-linecap="round"/>')
    return halo + glow(letters, w, GLOW, CORE, 1.5 * strength) + glow(ray, w * 0.9, ORANGE, ORANGE_CORE, 1.6 * strength)

def name(x, y, size, light):
    fill = NAVY if light else "#f2f7fc"
    d1, a1, _ = word_paths("Numerical", x, y, size)
    d2, a2, _ = word_paths("Solution", x, y + size * 1.12, size)
    return f'<path d="{d1} {d2}" fill="{fill}"/>', max(a1, a2)

def main():
    out = sys.argv[1] if len(sys.argv) > 1 else here
    for suffix, light in (("", False), ("-light", True)):
        g = grid(112, 158, 200, 60, 9, 10, 1.1, light)
        m = ns_mark(58, 40, 112, 4.6, light)
        t, adv = name(250, 108, 62, light)
        open(f"{out}/ns-logo{suffix}.svg", "w").write(doc(int(250 + adv + 40), 250, g + m + t, tile=not light, rx=28))
        # header: small, no tile, the monogram alone
        h = ns_mark(6, 4, 30, 2.0, light, 0.8)
        open(f"{out}/ns-header{suffix}.svg", "w").write(doc(52, 52, h, tile=False))
    # the big version for dark bands (the Home page's hero): the monogram over the grid, no tile
    gh = grid(175, 200, 300, 90, 10, 14, 1.5, False)
    open(f"{out}/ns-hero.svg", "w").write(doc(350, 265, gh + ns_mark(108, 28, 132, 5.0, False), tile=False))
    g3 = grid(32, 50, 52, 16, 6, 3, 0.8, False)
    open(f"{out}/ns-mark.svg", "w").write(doc(64, 64, g3 + ns_mark(13, 11, 34, 2.2, False), rx=13))
    letters, ray = ns_paths(3.2, 3.2, 9.6)
    m16 = (f'<path d="{letters}" fill="none" stroke="{CORE}" stroke-width="1.5" stroke-linecap="round" stroke-linejoin="round"/>'
           f'<path d="{ray}" fill="none" stroke="{ORANGE}" stroke-width="1.6" stroke-linecap="round"/>')
    open(f"{out}/ns-mark-16.svg", "w").write(doc(16, 16, m16, rx=3))

if __name__ == "__main__":
    main()
