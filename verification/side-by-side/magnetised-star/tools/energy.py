"""The magnetic energies and the work on the fluid from the fields of one time, on points of equal spacing h.

    E_mag = 1/2 int W b^2 sqrt(g),  E_alpha = 1/2 int alpha sqrt(g) B^2,  P = int alpha sqrt(g) v.(J x B),  J = curl(alpha B)
On a metric at rest without shift dE_alpha/dt = -P in ideal MHD, so loss - work is the scheme's own part. Written from these equations.
Arrays [x, y, z]: rho, alpha; g[6] = xx xy xz yy yz zz; B[3], v[3] the components measured by observers at rest on the slice (upper index)."""
import numpy as np


def lower(g, u): return np.stack([g[0] * u[0] + g[1] * u[1] + g[2] * u[2], g[1] * u[0] + g[3] * u[1] + g[4] * u[2], g[2] * u[0] + g[4] * u[1] + g[5] * u[2]])
def root(g): return np.sqrt(g[0] * (g[3] * g[5] - g[4] ** 2) - g[1] * (g[1] * g[5] - g[4] * g[2]) + g[2] * (g[1] * g[4] - g[3] * g[2]))
def cross(a, b): return np.stack([a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]])
def curl(w, h):
    d = [[np.gradient(w[k], h, axis=a, edge_order=2) for k in range(3)] for a in range(3)]
    return np.stack([d[1][2] - d[2][1], d[2][0] - d[0][2], d[0][1] - d[1][0]])


def energies(h, alpha, g, B, v, use=None):
    """(E_mag, the density of E_alpha times the cell's volume); use: 1 where the cell counts (not covered by a finer level)."""
    s, Bl, vl = root(g), lower(g, B), lower(g, v); B2, v2, vB = (B * Bl).sum(0), (v * vl).sum(0), (v * Bl).sum(0)
    use = 1.0 if use is None else use
    return float((0.5 * h ** 3 * s * use * w_b2(B2, v2, vB)).sum()), 0.5 * h ** 3 * alpha * s * use * B2


def w_b2(B2, v2, vB):
    """W b^2 with b^2 = B^2/W^2 + (v.B)^2."""
    W = 1 / np.sqrt(1 - v2)
    return W * (B2 / W ** 2 + vB ** 2)


def power(h, alpha, g, B, v):
    s = root(g); C = curl(alpha * lower(g, B), h)             # C = sqrt(g) J (upper index)
    return float(h ** 3 * (alpha * v * cross(C, s * B)).sum())  # alpha sqrt(g) v^i sqrt(g) [ijk] J^j B^k
