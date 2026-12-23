"""Set 1: rms in a band and strongest lines of the flat-space runs: python flat.py FILE..."""
import sys, numpy as np
F = ['gxx', 'gxy', 'alpha', 'betax', 'chi', 'Gamx', 'Theta']
def band(t, y, a, b, lo=.8, hi=1.6):
    s = (t >= a) & (t <= b); w = np.hanning(s.sum())[:, None]; n = s.sum()
    x = y[s] - np.polynomial.polynomial.polyval(t[s], np.polynomial.polynomial.polyfit(t[s], y[s], 2)).T
    om = 2 * np.pi * np.fft.rfftfreq(4 * n, t[1] - t[0]); P = abs(np.fft.rfft(x * w, 4 * n, axis=0)) ** 2 / (w ** 2).sum() / (2 * n)
    P = P.sum(1) / y.shape[1]; j = (om >= lo) & (om < hi)
    return np.sqrt(P[j].sum()), om, P
def main():
    for p in sys.argv[1:]:
        L = [v for v in (r.split() for r in open(p)) if len(v) == 337]; d = np.array(L, float); t = d[:, 0]; u = d[:, 1:].reshape(len(t), 48, 7)
        for name, sel in (('level 1', slice(0, 24)), ('level 0', slice(24, 48))):
            for f in (0, 1, 2, 3):
                r = [band(t, u[:, sel, f], a, a + 40)[0] if t[-1] >= a + 40 else np.nan for a in (20, 40, 80, 120, 160)]
                if t[-1] < 60: continue
                l, om, P = band(t, u[:, sel, f], max(t[-1] - 80, 20), t[-1])
                j = (om > .4) & (om < 4); o, q = om[j], np.sqrt(P[j]); q = q / q.max()
                pk = [i for i in range(1, len(q) - 1) if q[i] > q[i - 1] and q[i] > q[i + 1] and q[i] > .2]
                print('%-10s %s %-6s 20,40,80,120,160+40: %s | late 0.8-1.6: %.1e | lines %s' % (p.split('/')[-1], name, F[f], ' '.join('%.1e' % v for v in r), l, ' '.join('%.2f:%.2f' % (o[i], q[i]) for i in pk)))
if __name__ == '__main__': main()
