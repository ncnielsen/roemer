"""How far each puncture has moved from its first recorded place, or from (X, X, X): python track.py first|X FILE...  Look at this before judging any run with a hole."""
import sys, h5py, numpy as np
for p in sys.argv[2:]:
    g = h5py.File(p)['track']; t = g['t'][:]
    for n in sorted(k[1:] for k in g if k[0] == 'x'):
        X = np.array([g[a + n][:] for a in 'xyz']).T; x0 = np.array([float(sys.argv[1])] * 3) if sys.argv[1] != 'first' else X[0]; d = np.linalg.norm(X - x0, axis=1)
        print(p.split('/')[-1], 'puncture', n, ' '.join('%g:%.2f' % (t[i], d[i]) for i in sorted({abs(t - q).argmin() for q in np.arange(np.ceil(t[0] / 20) * 20, t[-1] + 1, 20)} | {len(t) - 1})))
