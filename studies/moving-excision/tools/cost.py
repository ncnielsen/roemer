"""Stage 1, item 4: the spacing the outflow mask requires and what a binary costs on the RTX 4090.

Speed of the GH kernels on the RTX 4090. The GH guide (docs/guide/src/generalized-harmonic.md on feat/gh-excision) gives
no measured speed. Two figures that are recorded:
  * upper bound, from the scalar–Gauss–Bonnet guide on feat/sgb (docs/guide/src/scalar-gauss-bonnet.md): its example
    run (6 levels of 65^3 points, finest spacing 0.1M, t_end = 100M, Courant 0.25, Berger–Oliger with two steps per
    parent step) "takes about 12 minutes on an RTX 4090". The sGB kernel solves an 11 x 11 system per point on top of
    the GH terms, and the 12 minutes include observers, refinement and refill, so the GH kernel is faster;
  * lower reference, the Z4c right-hand side, 13.3 ns per point on the RTX 4090 (commit 128d8fe, GP4 at n = 149).

Cost model of a binary on the GH tree: L levels, cubic boxes of n points per side (n odd, the GH tree uses one n),
spacing halving per level, dt_l = C h_l; on the levels whose boxes are smaller than the separation, one box per hole.
Four right-hand sides per RK4 step.

Memory [guess]: 24 GH fields x 8 bytes x about 6 copies (state, RK4 stages and accumulator, previous level for
Berger–Oliger) = 1.15 kB per point; the RTX 4090's 24 GB then hold about 20 million points.

Usage: python3 cost.py [h_finest ...]  (prints a table; the README quotes it)
"""
import sys

import numpy as np

C = 0.25


def sgb_ns_per_point_rhs():
    n, levels, h_f, t_end, minutes = 65, 6, 0.1, 100.0, 12.0
    steps = sum(t_end / (C * h_f * 2 ** (levels - 1 - l)) for l in range(levels))
    updates = n**3 * steps * 4
    return minutes * 60 / updates * 1e9


def binary_cost(h_f, ns, half_fine=3.0, outer=200.0, d=10.0, t_end=100.0):
    """Points and hours per t_end of evolution. Finest boxes of half-width half_fine (the horizon, r_+ = 2M on
    Kerr–Schild slices, plus a buffer) around each hole."""
    n = 2 * int(np.ceil(half_fine / h_f)) + 1
    levels = 1
    while (n - 1) / 2 * h_f * 2 ** (levels - 1) < outer:
        levels += 1
    pts = 0
    cost = 0.0
    for l in range(levels):  # l = 0 finest
        h = h_f * 2**l
        half = (n - 1) / 2 * h
        boxes = 2 if half < d / 2 + half_fine else 1
        pts += boxes * n**3
        cost += boxes * n**3 * (t_end / (C * h)) * 4 * ns * 1e-9
    return n, levels, pts, cost / 3600


def main(hs):
    ns_up = sgb_ns_per_point_rhs()
    print(f"sGB example on the RTX 4090: {ns_up:.0f} ns per point and right-hand side (upper bound for GH)")
    print("h_f/M  n  levels  points(M)  memory(GB)  hours/100M@13.3ns  hours/100M@%.0fns" % ns_up)
    for h in hs:
        n, L, p, c_lo = binary_cost(h, 13.3)
        _, _, _, c_hi = binary_cost(h, ns_up)
        print(f"{h:.4f} {n} {L} {p / 1e6:.1f} {p * 24 * 8 * 6 / 1e9:.0f} {c_lo:.2f} {c_hi:.2f}")


if __name__ == "__main__":
    main([float(x) for x in sys.argv[1:]] or [0.2, 0.125, 0.1, 1 / 16, 0.05, 1 / 32, 0.025])
