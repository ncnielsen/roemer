"""History of the band rms by field and region: python history.py WIDTH LO HI FILE..."""
import sys, numpy as np
from flat import band, F
W, lo, hi = map(float, sys.argv[1:4])
for p in sys.argv[4:]:
    d = np.array([v for v in (r.split() for r in open(p)) if len(v) == 337], float); t = d[:, 0]; u = d[:, 1:].reshape(len(t), 48, 7)
    for name, sel in (('level 1', slice(0, 24)), ('level 0', slice(24, 48))):
        for f in range(7):
            print(p.split('/')[-1], name, '%-6s' % F[f], ' '.join('%d:%.1e' % (a + W / 2, band(t, u[:, sel, f], a, a + W, lo, hi)[0]) for a in np.arange(0, t[-1] - W + .01, W)))
