"""A second way to the exact average of ../PLAN_SPIN06.md, to check verification/new-checks-0.16/reference/horizon_average.py     (needs mpmath)
Same equation, other steps: the curvature is written as 48 Re (r - i a cos(theta))^-6, the two integrals over r are exchanged, so that the outer one is exact,
int_r^oo dr'/Delta = ln((r - r_-)/(r - r_+)) / (r_+ - r_-), and the rest is integrated adaptively with 30 digits."""
from mpmath import inf, log, mp, mpc, mpf, nstr, quad, re, sqrt

mp.dps = 30


def average(a):
    a = mpf(a); rp, rm = 1 + sqrt(1 - a * a), 1 - sqrt(1 - a * a)
    source = lambda r: quad(lambda c: (r * r + a * a * c * c) * 48 * re((r - mpc(0, 1) * a * c) ** -6), [0, 1])
    return quad(lambda r: source(r) * log((r - rm) / (r - rp)) / (rp - rm), [rp, rp + mpf("0.01"), rp + mpf("0.3"), 3, 6, 20, 100, inf])


if __name__ == "__main__":
    for a in ("0", "0.5", "0.6"): print(a, nstr(average(a), 12))
