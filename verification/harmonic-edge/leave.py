"""How fast a violation of the constraints leaves: a pulse in the middle of the cube, in the linear matrix. python3 leave.py EDGE POINTS GAMMA0 SHIFT
EDGE: S-1 (section 11) or old (section 4); SHIFT times (0.3, 0.2, 0.1). Lengths in half widths; the table has the rms of C_a over the cube, in units of its first value."""
import sys
from penalty import *
edge, n, g0, shifted = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]); beta = SHIFT*shifted
A, X, h = build(n, 1, g0, beta)[:3] if edge == 'S-1' else corner.build(n, edge, g0, beta)[:3]
N = n**3; gi = flat(beta)[1]; D1 = operators(n, h)[0]; z = np.zeros(20*N); rng = np.random.default_rng(3); z[10*N:] = np.outer(rng.standard_normal(10), np.exp(-(X**2).sum(1)/.3**2)).ravel()
SYM = np.array([[PAIRS.index((min(a, b), max(a, b))) for b in range(4)] for a in range(4)])


def size(z):
    Z, Q = z[:10*N].reshape(10, N), z[10*N:].reshape(10, N); U = Z.reshape(10, n, n, n)
    d1 = np.stack([Q] + [np.moveaxis(np.tensordot(D1, U, (1, a+1)), 0, a+1).reshape(10, N) for a in range(3)])
    return np.sqrt((constraint(gi, np.moveaxis(d1[:, SYM], -1, 0))**2).sum(1).mean())


fast = abs(sp.linalg.eigs(A, k=1, which='LM', tol=1e-2, return_eigenvectors=False))[0]; every = int(np.ceil(1/min(.25*h, 2.2/fast))); dt = 1/every; first = size(z); last = 1.; print(edge, n, 'points, gamma0', g0, 'shift', shifted, 'steps of %.4f' % dt, flush=True)
for t in range(1, 41):
    for _ in range(every):
        k1 = A@z; k2 = A@(z + dt/2*k1); k3 = A@(z + dt/2*k2); k4 = A@(z + dt*k3); z = z + dt/6*(k1 + 2*k2 + 2*k3 + k4)
    if t in (1, 2, 3, 4, 6, 8, 10, 15, 20, 30, 40): print('   time %2d  C %.1e  psi %.1e' % (t, size(z)/first, abs(z[:10*N]).max()), flush=True)
