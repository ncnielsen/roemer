"""The strongest single modes l = 6..12 of a cce_worldtube record at one frequency: amplitude (1e-5) and phase in sliding windows, and the growth rate fitted
from the first window given. python modes.py FILE SERIES FN LO HI WIDTH START"""
import sys, re, h5py, numpy as np
p, ser, fn = sys.argv[1:4]; lo, hi, W, S = map(float, sys.argv[4:8])
g = h5py.File(p)[ser]; t = g['t'][:]; rows = []
for k in g:
    m = re.fullmatch(fn + r'_l(\d+)m(\d+)_(re|im)', k)
    if not m or not 6 <= int(m[1]) <= 12: continue
    y = g[k][:]; s = t >= max(S, t[-1] - 100); h = np.hanning(s.sum()); os = np.linspace(lo, hi, 101)
    x = y[s] - np.polyval(np.polyfit(t[s] - S, y[s], 3), t[s] - S); o = os[np.argmax([abs(np.sum(x * h * np.exp(1j * q * t[s]))) for q in os])]
    c = []; ts = []
    for a in np.arange(max(t[0], 20), t[-1] - W + .01, W / 2):
        s = (t >= a) & (t <= a + W); q = np.hanning(s.sum()); tt = t[s] - a; z = y[s] - np.polyval(np.polyfit(tt, y[s], 2), tt)
        c.append(2 * np.sum(z * q * np.exp(1j * o * t[s])) / q.sum()); ts.append(a + W / 2)
    c, ts = np.array(c), np.array(ts); j = ts >= S; r = np.polyfit(ts[j], np.log(abs(c[j])), 1)[0]
    rows.append((abs(c[-1]), k, o, r, ' '.join('%d:%.1f∠%+.1f' % (T, abs(v) * 1e5, np.angle(v)) for T, v in zip(ts, c))))
for a, k, o, r, s in sorted(rows, reverse=True)[:6]: print(k, 'ω %.3f' % o, 'rate %+.4f' % r, s)
