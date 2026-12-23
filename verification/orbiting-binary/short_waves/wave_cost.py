"""What more dissipation costs the (2,2) wave of the R1 binary on its way out: Psi4 of binary_r1 filtered with exp(−Δrate·path/v_g) for each level crossed (both tapered in time and cut at ω = 0.9; level 2 from 10 to 20, level 1 to 40, level 0 to r),
against the grid's truncation error, the difference of binary_r1 (M/32) and binary_r1f (M/48) after the best shift in time and phase. python wave_cost.py RESULTS"""
import sys, h5py, numpy as np
D = sys.argv[1] + '/'
w = np.linspace(1e-4, np.pi, 4000); sym = np.sqrt((30 - 32 * np.cos(w) + 2 * np.cos(2 * w)) / 12); vg = np.maximum(np.gradient(sym, w), .02)
def wave(n, r, t):
    g = h5py.File(D + n + '.h5')['waves']; return np.interp(t, g['t'][:], g[f'r{r}_l2m2_re'][:]) + 1j * np.interp(t, g['t'][:], g[f'r{r}_l2m2_im'][:])
def cost(y, dt, r, e0, e1):
    om = abs(2 * np.pi * np.fft.fftfreq(4 * len(y), dt)); a = np.zeros_like(om)
    for h, x0, x1 in ((.5, 10, 20), (1., 20, 40), (2., 40, r)):
        if min(x1, r) <= x0: continue
        for e, s in ((e1, 1), (e0, -1)): k = np.interp(om * h, sym, w); a += s * e / h * np.sin(k / 2) ** 6 / np.interp(k, w, vg) * (min(x1, r) - x0)
    return np.fft.ifft(np.fft.fft(y, 4 * len(y)) * np.exp(-np.minimum(a, 50)))[:len(y)]
t = np.arange(20, 249, .25)
for r in (30, 40, 50):
    T = np.interp(t, [20, 40, 235, 248], [0, 1, 1, 0]); T = np.sin(np.pi / 2 * T) ** 2      # tapered, and only ω < 0.9: no short waves in the comparison
    def low(y): om = abs(2 * np.pi * np.fft.fftfreq(4 * len(y), .25)); return np.fft.ifft(np.fft.fft(y * T, 4 * len(y)) * (om < .9))[:len(y)]
    y = low(wave('binary_r1', r, t)); s = (t > r + 45) & (t < 232); out = []
    for e in (.2, .3, .5): z = cost(y, .25, r, .1, e); out.append('ε %.1f: peak %.4f, largest difference %.2f%%' % (e, abs(z[s]).max() / abs(y[s]).max(), 100 * abs(z - y)[s].max() / abs(y[s]).max()))
    best = (9, 0, 0)
    for d in np.arange(-6, 6, .1):
        f = low(wave('binary_r1f', r, t + d)); c = np.vdot(f[s], y[s]); q = abs(y - f * c / abs(c))[s].max() / abs(y[s]).max(); best = min(best, (q, d, abs(f[s]).max() / abs(y[s]).max()))
    print('r', r, '|'.join(out), '| M/48 against M/32: largest difference %.2f%% (shift %.1f), peak ratio %.4f' % (100 * best[0], best[1], best[2]))
