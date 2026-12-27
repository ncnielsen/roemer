"""Reads each profile that code R writes to bs.dat (a named pipe) and keeps, per star, the numbers that its
family file lacks: phi(0), the areal and isotropic radii with 99 % and 98 % of the mass, and of the charge.
Usage: reader.py DIR  (writes DIR/radii.dat)"""
import os, sys, re
import numpy as np
from scipy.interpolate import CubicSpline
d = sys.argv[1]; pipe = os.path.join(d, 'bs.dat')

def star(text):
    a = np.array([l.split() for l in text.splitlines() if l and l[0] != '#'], float)
    r, phi, f, l = a.T
    x = r / (1 + r)                       # uniform in the solver
    R = r * np.sqrt(l / f)                # areal radius
    dR = CubicSpline(x, R)(x, 1) * (1 - x)**2
    m = 0.5 * R * (1 - dR**2 * f / l)     # Misner-Sharp mass
    sf = np.sqrt(f[-1]); M = 2 * r[-1] * (1 - sf) / (1 + sf)
    q = l**1.5 * r**2 * phi**2 / f**2 / (1 - x)**2
    Q = CubicSpline(x, q).antiderivative()(x)
    def at(y, frac):                      # first place, from the centre, where y reaches frac (y grows outwards)
        i = np.argmax(y >= frac) - 1
        s = CubicSpline(x[i-3:i+5], y[i-3:i+5] - frac)
        lo, hi = x[i], x[i+1]
        for _ in range(60):
            c = 0.5 * (lo + hi)
            lo, hi = (c, hi) if s(c) < 0 else (lo, c)
        return lo / (1 - lo), float(CubicSpline(x[i-3:i+5], R[i-3:i+5])(lo))
    y = m / M; y[:3] = 0
    r99, R99 = at(y, .99); r98, R98 = at(y, .98); _, RN = at(Q / Q[-1], .99)
    return [abs(phi[0]), M, R99, R98, RN, r99]

n = int(re.search(r'^Nr = (\d+)', open(os.path.join(d, 'a.par')).read(), re.M)[1]) - 1   # lines per profile
with open(os.path.join(d, 'radii.dat'), 'w') as out, os.fdopen(os.open(pipe, os.O_RDWR), 'r') as p:
    out.write('# phi0 M R99 R98 RN99 r99_isotropic\n')    # opened for both, so the solver never finds the pipe closed
    lines = []
    for line in p:
        if line.startswith('done'): break
        if line[0] == '#': lines = []; continue
        lines.append(line)
        if len(lines) == n:
            out.write(' '.join(f'{v:.12e}' for v in star(''.join(lines))) + '\n'); out.flush()
