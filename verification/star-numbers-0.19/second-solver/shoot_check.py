"""Second method: outward initial value integration (DOP853) in the f,g form of 1508.05395
with s(0)=1, started from a series at the centre, with bisection on the frequency.
The sign of f'-wg at the end tells on which side of the eigenvalue one is."""
import sys
import numpy as np
from scipy.integrate import solve_ivp
from stars import *

def integrate(y0, w, R):
    def f(r, y):
        F, H, m, s = y                      # H = r^2 (f' - w g)/s
        N = 1 - 2*m/r; E = H/r**2; g = -w*E/(s*N)
        S = g*g*N + F*F/(N*s*s)
        return [w*g + s*E, r*r*F/(s*N), r*r*.5*(E*E + S), s*r*(g*g + F*F/(N*N*s*s))]
    neg = lambda r, y: y[1] + 1e-9          # H < 0 : one side
    grow = lambda r, y: (y[0] - 0.02*y0) if r > (20 if y0 < .1 else 8) else -1.0   # f positive again: other side
    neg.terminal = grow.terminal = True
    far = lambda r, y: y[0] + 1.2*y0        # f large and negative
    far.terminal = True
    r0 = 1e-3
    a = y0*(1 - w*w)/6
    return solve_ivp(f, (r0, R), [y0 + a*r0**2, y0*r0**3/3, y0**2*r0**3/6, 1 + y0**2*r0**2/2],
                     method="DOP853", rtol=1e-12, atol=1e-15, events=[neg, grow, far])
for c, R in ((0.05, 60), (0.2, 45)):
    st = start(Proca()); d = 1 if c > st.c else -1
    s = solve(follow(st, d, stop=lambda q: (q.c - c)*d >= 0)[-1], [1, 0, 0], np.log(c))
    W = s.w/np.exp(s.L0)
    for Rm in (12.0,):
        so = integrate(c, W, Rm)
        a = s.at(so.t[-1])[:, 0]; F, H, m, S = so.y[:, -1]
        print("c=%g one integration with the BVP frequency, r=%.1f: m %.10f (bvp %.10f)  s/s0 %.10f (bvp %.10f)" %
              (c, so.t[-1], m, a[2], S, np.exp(a[3] - s.L0)), flush=True)
    side = lambda w: [len(e) for e in integrate(c, w, R).t_events]
    lo, hi = W*(1 - 1e-3), W*(1 + 1e-3); a = side(lo); b = side(hi)
    print(" sides", a, b, flush=True)
    if a == b: continue
    for _ in range(36):
        mid = .5*(lo + hi)
        if side(mid) == a: lo = mid
        else: hi = mid
    print(" frequency w/s0: bisection %.11f   bvp %.11f" % (.5*(lo + hi), W), flush=True)
