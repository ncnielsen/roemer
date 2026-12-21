#!/usr/bin/env python3
"""Number of unknowns of FUKA's BNS Newton system (Kadath, commit 34513e8) and the memory of its
dense Jacobian, from the code's own counting rules:

- domains: Space_bin_ns (src/Space/Bin_ns/space_bin_ns.cpp): per star a nucleus, an outer-adapted
  and an inner-adapted shell (+ nshells), 5 bispheric domains, outer_shells shells and the
  compactified domain; spherical domains have (res, res, res-1) points and (res, res, res+1)
  coefficients, bispheric ones (res, res, res); binary.res is the only resolution used.
- unknowns per field and domain: nbr_unknowns_val_domain of Domain_nucleus, Domain_shell,
  Domain_shell_outer_adapted, Domain_compact, Domain_bispheric_* (src/Domain/...): coefficients
  minus the regularity / Nyquist ones; equatorial symmetry (theta in [0, pi/2], phi bases COS/SIN).
- fields: P, N, bet^x, bet^y (symmetric in z), bet^z (antisymmetric), H, phi, in all 12 domains
  (bns_xcts_solver_imp.cpp, bns_xcts_stages.cpp: H and phi are set to 0 outside the stars by
  equations, not removed); the two adapted surfaces (Space_bin_ns::nbr_unknowns_from_adapted);
  6 numbers in the TOTAL stage (xaxis, ome, Hc1, Hc2, omes1, omes2).

Check: res 11 gives 91,864, the solver's own "DOF / rank = 91864 x 91864 / 16".
"""
import itertools
import sys


def _theta_base(k, anti):
    m = k // 2
    if not anti:
        return 'COS_EVEN' if m % 2 == 0 else 'SIN_ODD'
    return 'COS_ODD' if m % 2 == 0 else 'SIN_EVEN'


def spherical(nc, anti, nucleus):
    n0, n1, n2 = nc
    res, kmin = 0, 2
    for k in range(n2):
        if k == 1 or k == n2 - 1:
            continue
        bt = _theta_base(k, anti)
        for j in range(n1):
            if bt == 'COS_EVEN' and j == 0 and k >= kmin:
                continue
            if bt == 'COS_ODD' and (j == n1 - 1 or (j == 0 and k >= kmin)):
                continue
            if bt == 'SIN_EVEN' and ((j == 1 and k >= kmin + 2) or j == 0 or j == n1 - 1):
                continue
            if bt == 'SIN_ODD' and ((j == 0 and k >= kmin + 2) or j == n1 - 1):
                continue
            l = 2 * j if bt in ('COS_EVEN', 'SIN_EVEN') else 2 * j + 1
            for i in range(n0):
                if nucleus:
                    if l % 2 == 0 and l > 0 and i == 0:
                        continue
                    if l % 2 == 1 and ((l > 1 and i == 0) or i == n0 - 1):
                        continue
                res += 1
    return res


def bispheric(nc, anti, idx):
    res = 0
    for pos in itertools.product(*[range(x) for x in nc]):
        p2, q, nq = pos[2], pos[idx], nc[idx]
        if not anti:
            if (p2 % 2 == 1 and q == nq - 1) or (p2 != 0 and p2 % 2 == 0 and q == 0):
                continue
        else:
            if p2 == 0 or p2 == nc[2] - 1:
                continue
            if (p2 % 2 == 1 and q == nq - 1) or (p2 % 2 == 0 and q == 0):
                continue
        res += 1
    return res


def adapted_surface(nc):
    r = 0
    for k in range(nc[2]):
        if k in (1, nc[2] - 1):
            continue
        mm = k // 2
        jmax = nc[1] if mm % 2 == 0 else nc[1] - 1
        jmin = 1 if k >= 4 else 0
        r += max(0, jmax - jmin)
    return r


def unknowns(res, nshells=0, outer_shells=0, doubles=6):
    sc, bc = (res, res, res + 1), (res, res, res)

    def sph_dom(nucleus):  # 6 symmetric scalars + bet^z
        return 6 * spherical(sc, False, nucleus) + spherical(sc, True, nucleus)

    star = sph_dom(True) + (2 + nshells) * sph_dom(False)
    bis = sum(6 * bispheric(bc, False, i) + bispheric(bc, True, i) for i in (1, 1, 0, 1, 1))
    outer = (1 + outer_shells) * sph_dom(False)
    return 2 * star + bis + outer + 2 * adapted_surface(sc) + doubles


if __name__ == '__main__':
    resolutions = [int(a) for a in sys.argv[1:]] or [9, 11, 13]
    print(f"{'res':>4} {'N':>8} {'8N^2 GB':>9} {'stock 5x':>9} {'2d 2x':>7} {'1d 1x':>7}")
    for r in resolutions:
        n = unknowns(r)
        g = 8.0 * n * n / 1e9
        print(f"{r:>4} {n:>8} {g:>9.1f} {5 * g:>9.1f} {2 * g:>7.1f} {g:>7.1f}")
