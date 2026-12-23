"""Exponential rate of the band rms (0.8 < ω < 2.5, level 1) from T0 on: python growth.py T0 FILE..."""
import sys, numpy as np
from flat import band, F
T0 = float(sys.argv[1])
for p in sys.argv[2:]:
    d = np.array([v for v in (r.split() for r in open(p)) if len(v) == 337], float); t = d[:, 0]; u = d[:, 1:].reshape(len(t), 48, 7); a = np.arange(T0, t[-1] - 40 + .01, 20); o = []
    for f in (1, 3, 5, 6):
        b = np.array([band(t, u[:, :24, f], x, x + 40, .8, 2.5)[0] for x in a]); o.append('%s %+.4f (%.1e to %.1e)' % (F[f], np.polyfit(a, np.log(b), 1)[0], b[0], b[-1]))
    print(p.split('/')[-1], 't to %g' % t[-1], ' '.join(o))
