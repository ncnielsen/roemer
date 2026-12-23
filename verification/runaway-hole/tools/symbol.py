"""Question (d): the largest RK4 amplification |R(λ dt)| over all grid waves k h in [0, π]^3, courant C = dt/h (the same on every level).
Per wave: dissipation -(ε/h) Σ sin^6(k_a h/2); a wave pair of speed c with the program's operators (∂a∂a: five points, mixed: product), ± i c sqrt(-k²); upwind
advection with a shift β. The program's own 22 x 22 matrix of flat space is in the short-wave study (st_*.txt); this is the scalar model."""
import numpy as np
R = lambda z: abs(1 + z + z**2/2 + z**3/6 + z**4/24)
q = np.linspace(-np.pi, np.pi, 49); X, Y, Z = np.meshgrid(q, q, q, indexing='ij')
ko = sum(np.sin(a/2)**6 for a in (X, Y, Z)); d2 = sum((-2*np.cos(2*a) + 32*np.cos(a) - 30)/12 for a in (X, Y, Z))
def up(a, b):  # β ∂ by the lopsided stencil
    s = np.sign(b) or 1; e = lambda k: np.exp(1j*k*s*a); return abs(b)*(-3*e(-1) - 10 + 18*e(1) - 6*e(2) + e(3))/12
if __name__ == '__main__':
    print('limit of the dissipation alone: 3 eps C < 2.785')
    for C in (.25, .125):
        for eps in (0, .1, .2, .3, .5, .9, 1.):
            row = ['%.3f' % R(-3*eps*C)]
            for c, b in ((1, 0), (2**.5, 0), (2/3**.5, 0), (2**.5*.3, .2), (.05, .2), (0, .3), (.7, .4)):
                L = -eps*ko + sum(up(a, b) for a in (X, Y, Z)); w = c*np.sqrt(np.maximum(-d2, 0))
                row.append('%.6f' % max(R(C*(L + 1j*w)).max(), R(C*(L - 1j*w)).max()))
            print('C %.3f eps %.1f  checkerboard %s  largest |R| for (speed, shift) = (1,0) (1.41,0) (1.15,0) (0.42,.2) (0.05,.2) (0,.3) (.7,.4):' % (C, eps, row[0]), *row[1:])
