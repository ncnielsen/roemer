"""Where the lapse of binary_r1_movie carries the short waves (z = 0 plane, every M): for each level and band, the rms on rings and the net radial flux
Im(conj(a) d_r a) of the band's Fourier components divided by |a|^2 k: +1 all outgoing, −1 all incoming, 0 standing. python plane.py DIR T0 T1"""
import sys, h5py, numpy as np
D, a, b = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
fs = [h5py.File(f'{D}/{i:06d}.h5') for i in range(a, b + 1)]
for lev in (1, 2, 3, 4):
    k = f'level{lev}_box1'
    try: u = np.array([f[k + '/alpha'][0] for f in fs], float); h = fs[0][k].attrs['spacing']; o = fs[0][k].attrs['origin_xyz']
    except (KeyError, ValueError) as e: print(k, 'boxes changed', e); continue
    if any(tuple(f[k].attrs['origin_xyz']) != tuple(o) for f in fs): print(k, 'moved'); continue
    n = u.shape[1]; tt = np.arange(len(u)) - (len(u) - 1) / 2; V = np.vander(tt / tt[-1], 4); q, _ = np.linalg.qr(V)
    u = u - np.tensordot(q, np.tensordot(q.T, u, 1), 1)
    w = np.hanning(len(u))[:, None, None]; U = np.fft.fft(u * w, axis=0); om = -2 * np.pi * np.fft.fftfreq(len(u))   # e^{-iωt}
    x = o[0] + h * np.arange(n); y = o[1] + h * np.arange(n); Y, X = np.meshgrid(y, x, indexing='ij'); R = np.hypot(X, Y)
    for lo, hi in ((.35, .8), (.95, 1.25), (1.25, 1.8), (1.9, 2.3)):
        A = U[(om >= lo) & (om < hi)]; g1 = np.gradient(A, h, axis=1); g2 = np.gradient(A, h, axis=2)
        P = (abs(A) ** 2).sum(0) * 2 / (w ** 2).sum() / len(u); gr = (Y * g1 + X * g2) / np.maximum(R, h); F = np.imag(np.conj(A) * gr).sum(0); G = np.sqrt((abs(A) ** 2).sum(0) * (abs(g1) ** 2 + abs(g2) ** 2).sum(0))
        L = x[-1]; ed = np.linspace(L * .25, L, 7); e = [(R >= p) & (R < q) & (np.maximum(abs(X), abs(Y)) < L - 4 * h) for p, q in zip(ed, ed[1:])]
        print(f'{k} h={h} ω {lo}-{hi}', ' '.join('r%.0f:%.1e(%+.2f)' % (R[m].mean(), np.sqrt(P[m].mean()), F[m].sum() / G[m].sum()) for m in e))
