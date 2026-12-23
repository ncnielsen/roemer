"""rms of the modes l = 6..12 of cce_worldtube series in bands of omega, in windows of time: python band.py WIDTH FILE..."""
import sys, re, h5py, numpy as np
def modes(g, fn, lo=6, hi=12):
    t = g['t'][:]; y = [g[k][:] for k in g if (m := re.fullmatch(fn + r'_l(\d+)m(\d+)_(re|im)', k)) and lo <= int(m[1]) <= hi]
    return t, np.array(y).T
def spec(t, y, a, b):
    s = (t >= a - 1e-9) & (t <= b + 1e-9); n = s.sum(); x = y[s]; tt = t[s] - a; w = np.hanning(n)[:, None]
    x = x - np.polynomial.polynomial.polyval(tt, np.polynomial.polynomial.polyfit(tt, x, 2)).T
    return 2 * np.pi * np.fft.rfftfreq(4 * n, t[1] - t[0]), (abs(np.fft.rfft(x * w, 4 * n, axis=0)) ** 2).sum(1) / (w ** 2).sum() / (2 * n)
if __name__ == '__main__':
    W = float(sys.argv[1])
    for p in sys.argv[2:]:
        f = h5py.File(p)
        for k in sorted(k for k in f if k.startswith('cce_worldtube')):
            for fn in ('gxx', 'alpha', 'betax'):
                t, y = modes(f[k], fn); r = []
                for a in np.arange(t[0], t[-1] - W + 1e-9, W / 2):
                    om, P = spec(t, y, a, a + W); b = lambda lo, hi: np.sqrt(P[(om >= lo) & (om < hi)].sum())
                    r.append('%d:%.1e/%.1e' % (a + W / 2, b(.8, 1.6), b(1.6, 2.5)))
                print(p.split('/')[-1], 'r', f.attrs[k + '.radius'].decode() if k + '.radius' in f.attrs else k, fn, ' '.join(r))
