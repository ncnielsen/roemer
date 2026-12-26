"""MAG-1 by hand: a vector potential that is the discrete gradient of a function has no magnetic field. Is that still so in the ghost layers after the
outer boundary has filled them? Own staggered lattice in two dimensions (x normal to the edge, y along it), no code of the solver.
A_x lives at (i+1/2, j), A_y at (i, j+1/2), B_z = dA_y/dx - dA_x/dy at (i+1/2, j+1/2). Ghost values, layer by layer outward:
  extrapolate: both components linear;  gradient: A_x constant, A_y linear;  fixed: A_x and A_y held at another instant's values (here: zero)"""
import numpy as np
phi = lambda x, y: np.sin(2.1 * x + 0.3) * np.cos(1.7 * y) + 0.4 * np.cos(1.3 * x - 0.8 * y)
def largest(n, rule, g=3):
    h = 2.0 / (n - 1); i = np.arange(n + g); y = -1 + h * np.arange(n); x = -1 + h * i
    P = phi(x[:, None], y[None, :])
    ax = (P[1:] - P[:-1]) / h                      # (n+g-1, n)
    ay = (P[:, 1:] - P[:, :-1]) / h                # (n+g, n-1)
    for m in range(g):                             # the layers beyond the last active vertex n-1
        k = n - 1 + m                              # A_x between k and k+1; A_y at k+1
        ax[k] = {'extrapolate': 2 * ax[k - 1] - ax[k - 2], 'gradient': ax[k - 1], 'fixed': 0 * ax[k - 1]}[rule]
        ay[k + 1] = {'extrapolate': 2 * ay[k] - ay[k - 1], 'gradient': 2 * ay[k] - ay[k - 1], 'fixed': 0 * ay[k]}[rule]
    b = (ay[1:] - ay[:-1]) / h - (ax[:, 1:] - ax[:, :-1]) / h
    ghost, active = np.abs(b[n - 1:]).max(), np.abs(b[:n - 1]).max()
    # the upwind term of the edge field: half the jump of B across the last active edge; its curl is what changes B there: jump / (2 h)
    rate = np.abs(b[n - 1] - b[n - 2]).max() / (2 * h)
    return active, ghost, rate
print('points  rule          B inside   B in the ghosts   rate of B from the upwind term')
for rule in ('extrapolate', 'fixed', 'gradient'):
    for n in (17, 33, 65, 129): print(f'{n:5d}   {rule:12s}  %.1e    %.3e         %.3e' % largest(n, rule))
