"""Eigenvalues of the linearised semi-discrete Z4c system (flat space, default gauge and damping, h = 1): python symbol.py STENCIL_EPS0 STENCIL_EPS"""
import sys, numpy as np
def load(p):
    a = np.loadtxt(p); return a[:, :3], a[:, 3].astype(int), a[:, 4].astype(int), a[:, 5]
def ev(st, k):
    x, r, c, v = st; M = np.zeros((22, 22), complex)
    np.add.at(M, (r, c), v * np.exp(-1j * x @ k))        # displaced point at 0, response at x: u_x = Σ_y S(x−y) u_y
    return np.linalg.eigvals(M)
s0, s1 = load(sys.argv[1]), load(sys.argv[2])
dirs = {'axis': (1, 0, 0), 'face diagonal': (1, 1, 0), 'body diagonal': (1, 1, 1)}
for n, d in dirs.items():
    print(n)
    for q in np.arange(1, 11) * np.pi / 10:
        l0, l1 = ev(s0, q * np.array(d, float)), ev(s1, q * np.array(d, float))
        print('  k_a h = %.2f  ω h:' % q, ' '.join('%.2f' % w for w in sorted({round(abs(z.imag), 2) for z in l0})), '  damping at ε: %.4f..%.4f  growth at ε=0: %.4f' % (-l1.real.max(), -l1.real.min(), l0.real.max()))
