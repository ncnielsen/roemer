"""What Gamma-tilde the two outer layers of a radiative root box should hold, for the kinds of data the code offers.
A boosted star or boson star of mass M and speed v: far field of a boosted mass in isotropic coordinates."""
import sys
sys.path.insert(0, "<SCRATCH>/areas/spacetime/py"); sys.path.insert(0, "<SCRATCH>/areas/spacetime/check")
import numpy as np
from jets import *
from phys import *
s = Space(3)
def coords(p): 
    out = []
    for k in R3:
        v = np.zeros(s.n); v[0] = p[k]; m = [0, 0, 0]; m[k] = 1; v[s.pos[tuple(m)]] = 1.0; out.append(Jet(s, v))
    return out
def boosted(p, M, v):
    """spatial metric at t = 0 of a mass M (isotropic Schwarzschild) boosted along x: g_xx = W^2(psi^4 - v^2 a^2), others psi^4"""
    x, y, z = coords(p); W = 1 / np.sqrt(1 - v * v)
    r = ((x * W) * (x * W) + y * y + z * z).pow(0.5)
    psi4 = (M / (r * 2.0) + 1.0).pow(4.0); a = (1.0 - M / (r * 2.0)) / (1.0 + M / (r * 2.0))
    o = Jet.const(s, 0.0)
    return [[(psi4 - a * a * (v * v)) * (W * W), o, o], [o, psi4, o], [o, o, psi4]]
def kerr_schild(p, M):
    x = coords(p); r = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).pow(0.5); q = r * r * r
    return [[x[i] * x[j] * (2 * M) / q + (1.0 if i == j else 0.0) for j in R3] for i in R3]
def gam(g):
    gi, det = inv3(g); chi = det.pow(-1 / 3); return [-sum((gi[i][j] / chi).D(j).x for j in R3) for i in R3]
for R in (12.0, 30.0, 100.0, 256.0):
    print("R = %5.0f M: Kerr-Schild |Gamma| %.1e; boosted mass v = 0.1: %.1e, v = 0.3: %.1e, v = 0.5: %.1e" % (R, np.linalg.norm(gam(kerr_schild((R, 0, 0), 1.0))),
        *[max(np.linalg.norm(gam(boosted(p, 1.0, v))) for p in ((R, 0, 0), (0, R, 0), (R * .7, R * .7, 0))) for v in (0.1, 0.3, 0.5)]))
