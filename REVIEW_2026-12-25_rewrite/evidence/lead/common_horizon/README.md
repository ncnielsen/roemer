# Two common surfaces around two holes (ANA-2)

`two_surfaces.py` finds both surfaces with zero expansion around two holes at rest by shooting from the axis with the exact conformal factor: no grid, no spherical harmonics
(`two_surfaces.txt` is its output). Its last column shows that a simple test does not tell them apart: the mean expansion of a surface enlarged by 1 % is positive for both.
`probe/` calls the library's finder on the same data (97 points a side, spacing 0.03, l up to 8), first as the library does it, then from each of five starting ellipsoids (`finder.txt`).
The narrowest start, which the library tries first, gives the inner surface at distances of 0.60, 0.70, 0.74 and 0.76 M; the other four give the outer one.
