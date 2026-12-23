"""Band rms of Psi4 modes l = 3, 4 (m = 0, 2) of finished runs by window: python psi4_lines.py LO HI FILE..."""
import sys, h5py, numpy as np
lo, hi = map(float, sys.argv[1:3])
for p in sys.argv[3:]:
    g = h5py.File(p)['waves']; t0 = g['t'][:]; t = np.arange(0, t0[-1], np.median(np.diff(t0))); T = t[-1]
    for r in sorted({int(k.split('_')[0][1:]) for k in g if k != 't'}):
        out = []
        for a in np.arange(40, T - 39, 20):
            s = (t >= a) & (t < a + 40); w = np.hanning(s.sum()); P = 0
            for m in ('l4m0', 'l4m2', 'l3m2'):
                for c in ('re', 'im'):
                    x = np.interp(t, t0, g[f'r{r}_{m}_{c}'][:])[s]; x = x - np.polyval(np.polyfit(t[s] - a, x, 3), t[s] - a); P = P + abs(np.fft.rfft(x * w)) ** 2 * 2 / len(x) / (w ** 2).sum()
            om = 2 * np.pi * np.fft.rfftfreq(s.sum(), t[1] - t[0]); out.append('%d:%.1e' % (a + 20, np.sqrt(P[(om >= lo) & (om < hi)].sum())))
        print(p.split('/')[-1], 'r', r, ' '.join(out))
