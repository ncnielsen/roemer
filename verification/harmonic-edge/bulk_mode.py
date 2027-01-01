"""Do short waves grow without any edge? The equations of penalty_hole.py inside, constant shift, endless grid: the largest growth rate over all
wave vectors but zero. python3 bulk_mode.py; lengths in half widths, rates in 1/(half width)."""
import sys
from penalty import *


def growth(beta, g0, h, sig=.1, count=12):
    g, gi = flat(beta); best = (-9, None); tl = np.array([-1., 0, 0, 0]); t = np.r_[1., -beta]
    K = np.linspace(-np.pi, np.pi, 2*count, endpoint=False)
    for kx in K:
        for ky in K:
            for kz in K[K >= 0]:
                k = np.array([kx, ky, kz])
                if not k.any(): continue   # (constants: rate 0)
                D = 1j*(8*np.sin(k) - np.sin(2*k))/6/h; D2 = (-30 + 32*np.cos(k) - 2*np.cos(2*k))/12/h**2; KO = -sig/(64*h)*((2 - 2*np.cos(k))**3).sum()
                psi = sum(gi[a+1, b+1]*(D2[a] if a == b else D[a]*D[b]) for a in range(3) for b in range(3)); M = np.zeros((20, 20), complex); I = np.eye(10)
                M[:10, :10] = KO*I; M[:10, 10:] = I; M[10:, :10] = psi*I; M[10:, 10:] = (2*beta@D + KO)*I
                for j, (u, v) in enumerate(PAIRS):
                    for c in range(4):
                        d1 = np.zeros((1, 4, 4, 4)); d1[0, c, [u, v], [v, u]] = 1; C = constraint(gi, d1)
                        add = ten(-g0*(e('a,nb->nab', tl, C) + e('a,nb->nba', tl, C) - e('ab,n->nab', g, C@t)))[0]
                        if c == 0: M[10:, 10+j] += add
                        else: M[10:, j] += add*D[c-1]
                w = la.eigvals(M); q = w[np.argmax(w.real)]
                if q.real > best[0]: best = (q.real, q.imag, k)
    return best


for g0h, h in ((12.8, .2), (8., .125), (6.4, .2), (3.2, .2)):
    for b in (0., .06):
        q = growth(b*np.array([1., 0, 0]), g0h/h, h); print('gamma0 h = %4.1f, h = %.3f, shift %.2f along x: rate %+.3f, frequency x spacing %.2f, k h = %s' % (g0h, h, b, q[0], abs(q[1])*h, np.round(q[2], 2)), flush=True)
