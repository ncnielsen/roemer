"""Psi4 (2,m) of runs against a reference: python harm.py REF FILE...: largest |difference| / largest |reference| for t > r + 5, and the amplitude ratio at the peak"""
import sys, h5py, numpy as np
G = lambda p: h5py.File(p)['waves']
ref = G(sys.argv[1]); t = ref['t'][:]
for p in sys.argv[2:]:
    g = G(p); T = g['t'][:]
    for r in sorted({int(k.split('_')[0][1:]) for k in ref if k != 't'}):
        out = []
        for m in (0, 1, 2):
            z = lambda h: h[f'r{r}_l2m{m}_re'][:] + 1j * h[f'r{r}_l2m{m}_im'][:]
            a = z(ref); b = np.interp(t, T, z(g).real) + 1j * np.interp(t, T, z(g).imag); s = (t > r + 5) & (t < min(t[-1], T[-1])) & (t >= T[0])
            out.append('(2,%d) max %.1e: diff %.2f%% ratio %.4f' % (m, abs(a[s]).max(), 100 * abs(a - b)[s].max() / abs(a[s]).max(), abs(b[s]).max() / abs(a[s]).max()))
        print(p.split('/')[-1], 'r', r, ' | '.join(out))
