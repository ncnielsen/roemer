"""Check S of PLAN.md: the amended edge. Two parts, so that they can run side by side.

    python3 radial_amended.py RADIAL_MODEL_FOLDER stable|offset
"""
from radial import *  # noqa: F401,F403


def strength(g):
    DAMPING[f"{g}"] = (lambda r: g + 0 * r, lambda r: 1 + 0 * r, 0.0)
    return f"{g}"


def edge(grid, g):
    return Edge(grid, g if g == "D2" else strength(g), derived=1.0)


def equal(a, b):
    """To 5 %, or to 1e-5 for slower rates."""
    return abs(a - b) <= max(0.05 * max(abs(a), abs(b)), 1e-5)


def first(c):
    """The leading mode that is not neutral, and how many are."""
    w, _ = c.modes()
    flat = np.abs(w) < NEUTRAL
    k = next(k for k in np.where(~flat)[0] if w[k].imag >= -1e-12)
    return w[k], int(flat.sum())


def stable():
    for what, cases in (("S1", [(R, g) for R in (24.0, 40.0, 64.0) for g in (0.7, 1.5)]), ("S2", [(R, g) for R in (32.0, 48.0) for g in (0.5, 1.0, 2.0)]),
                        ("reported", [(R, "D2") for R in (24.0, 32.0, 48.0, 64.0)])):
        for R, g in cases:
            z, flat = zip(*(first(edge(grid, g)) for grid in (Cheb(64, 1.5, R), Cheb(96, 1.5, R), Points(200, 1.5, R))))
            same = all(equal(z[1].real, x.real) and equal(z[1].imag, x.imag) for x in z)
            good = same and all(x.real <= 1e-5 for x in z)
            print(f"{what} R {R} gamma0 {g}: " + ", ".join(f"{x.real:+.3e} {x.imag:+.3e}i" for x in z) + f"; neutral {flat}; equal {same}"
                  + ("" if what == "reported" else ("  met" if good else "  MISSED")), flush=True)


def offset():
    for R in (24.0, 40.0, 64.0):
        for g in (0.7, 1.5):
            c = edge(Cheb(64, 1.5, R), g)
            P = expm(1000 * c.L)
            y = c.start()
            m = [c.measures(y)]
            for _ in range(10):
                y = P @ y
                m.append(c.measures(y))
            a, b = m[5]["metric"], m[10]["metric"]
            print(f"S3 R {R} gamma0 {g}: error of the metric {m[0]['metric']:.3e} at the start, {m[1]['metric']:.3e} at 1000M, {a:.3e} at 5000M, {b:.3e} at 10000M; constraint "
                  f"{m[0]['constraint']:.1e} and {m[10]['constraint']:.1e}" + ("  met" if b <= 1.01 * a else "  MISSED"), flush=True)
    for R in (32.0, 48.0):
        grows = lambda g: first(edge(Cheb(64, 1.5, R), g))[0].real > 1e-5
        low, high = 0.1, 0.7
        assert grows(low) and not grows(high)
        while high - low > 0.005:
            mid = 0.5 * (low + high)
            low, high = (mid, high) if grows(mid) else (low, mid)
        print(f"S4 R {R}: growth begins below gamma0 = {low:.3f} to {high:.3f}" + ("  met" if 0.32 <= 0.5 * (low + high) <= 0.39 else "  MISSED"), flush=True)


{"stable": stable, "offset": offset}[sys.argv[2]]()
