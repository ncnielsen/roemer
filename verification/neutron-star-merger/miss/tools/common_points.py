"""Values of two exports at the points they share: python3 common_points.py A.values nA B.values nB
The coarsest boxes (nA^3 and nB^3 points, the same half-width) come first in each file; compares every common point."""
import sys
import numpy as np
sys.argv, args = sys.argv[:1] + ["", ""], sys.argv[1:]
from math import gcd
import struct


def head(p):
    with open(p, "rb") as f:
        assert f.read(8) == b"NRLVAL02"; n = struct.unpack("<Q", f.read(8))[0]; f.seek(16 + 8 * 29 + 200)
        k = struct.unpack("<Q", f.read(8))[0]; return n, f.tell() + k


def coarse(p, n, step):
    tot, o = head(p); a = np.memmap(p, "<f8", "r", o, (24, tot))[:, : n**3].reshape(24, n, n, n)
    return np.array(a[:, ::step, ::step, ::step])


(pa, na, pb, nb) = args; na, nb = int(na), int(nb); g = gcd(na - 1, nb - 1)
a, b = coarse(pa, na, (na - 1) // g), coarse(pb, nb, (nb - 1) // g)
d = np.abs(a - b).reshape(24, -1).max(1); m = np.abs(a).reshape(24, -1).max(1)
print(f"{(g + 1)**3} common points; largest difference relative to each field's largest value: {np.max(d[m > 0] / m[m > 0]):.2e}; coordinates {np.max(d[:3] / m[:3]):.2e}")
