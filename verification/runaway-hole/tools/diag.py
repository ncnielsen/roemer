"""Table of the diagnostics: python diag.py [-s] [every=5] FILE...   -s: one summary line per run.
Columns of a line (tools/switches.patch, diag.rs): t, track 3, centroid 3, -beta 3, Gamma 3, alpha, chi, |det-1| tr A (all; r > 1), five of each shell 0-0.5, 0.5-1, 1-1.4
(H, M, P_i), then P_i J_i at r = 1, 1.4, 2.8, 6, 12, 18."""
import sys, numpy as np
def load(p):
    try: return np.atleast_2d(np.loadtxt(p))
    except OSError: return np.zeros((0, 0))
def rate(d):
    """Growth rate of |v| (track, over 1 M) where the distance is 0.03 to 0.5, and the ratio of v over that stretch."""
    x = d[:, 1:4]; t = d[:, 0]; s = np.linalg.norm(x - x[0], axis=1); n = max(1, round(1/(t[1]-t[0]))) if len(t) > 1 else 1
    v = np.linalg.norm(x[2*n:] - x[:-2*n], axis=1)/(t[2*n:] - t[:-2*n]); tm = t[n:-n]; sm = s[n:-n]
    late = np.nonzero(sm < .03)[0]; i0 = late[-1] + 1 if len(late) else 0; k = np.arange(len(tm)) >= i0; k &= sm < .5
    if k.sum() < 4: return np.nan, np.nan
    return np.polyfit(tm[k], np.log(v[k]), 1)[0], v[k].max()/v[k].min()
if __name__ == '__main__':
    a = sys.argv[1:]; S = '-s' in a; a = [q for q in a if q != '-s']; e = 5.
    if '=' in a[0]: e = float(a.pop(0).split('=')[1])
    for p in a:
        d = load(p)
        if not d.size: print(p, 'no output'); continue
        n = p.split('/')[-1][:-4]; s = np.linalg.norm(d[:, 1:4] - d[0, 1:4], axis=1); c = np.linalg.norm(d[:, 4:7] - d[:, 1:4], axis=1)
        if S:
            g = lambda t: '%6.3f' % s[abs(d[:, 0] - t).argmin()] if d[-1, 0] >= t - .3 else '  -   '
            print('%-6s t=%5.1f  dist at 10 20 30 40 60: %s  rate %.3f (x%.0f)  now at (%.3f %.3f %.3f)' % (n, d[-1, 0], ' '.join(g(t) for t in (10, 20, 30, 40, 60)), *rate(d), *(d[-1, 1:4] - d[0, 1:4])))
            continue
        print(n, '| t dist cen-track | -beta | alpha chi | det trA (r>1: det trA) | H M in 0-.5, .5-1, 1-1.4 | P r=1.4 | P r=6 | P r=12 | J r=2.8')
        f = lambda v: '(' + ' '.join('%7.4f' % q for q in v) + ')'
        for i, r in enumerate(d):
            if abs(r[0]/e - round(r[0]/e)) > 1e-6: continue
            print('%5.1f %.4f %.3f %s %.3f %.4f  %.1e %.1e (%.1e %.1e)  %.1e %.1e  %.1e %.1e  %.1e %.1e  %s %s %s %s' % (r[0], s[i], c[i], f(r[7:10]), r[13], r[14], *r[15:19], *r[19:21], *r[24:26], *r[29:31], f(r[40:43]), f(r[52:55]), f(r[58:61]), f(r[49:52])))
