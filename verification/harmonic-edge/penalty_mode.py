"""The slow mode of form S-1 with the full shift, taken apart by field (on each face) and by condition.
By condition: the rate is w*(A z)/(w*z) with the left eigenvector w, and A is linear in the 1/r of each condition, so the share of each is its derivative: what the rate loses, to first order, when that 1/r is taken away.
Also the derivative towards 1/R, R the time that light takes from the centre (one derivative, not an eigenvalue of that form)."""
import sys; from penalty import *
import penalty
import scipy.sparse.linalg as sl
n, g0 = int(sys.argv[1]) if len(sys.argv) > 1 else 11, 1.
NAMES = ['d^a d^b h', 'h_dm', 'h_dA', 'wave']
plain = penalty.conditions


def light_travel(x, beta):
    """R: how long light takes from the cube's centre to x, in flat space whose coordinates move with the shift; r without one."""
    b2 = beta@beta; bx = x@beta; return (bx + np.sqrt(bx**2 + (1 - b2)*(x**2).sum(-1)))/(1 - b2)


def check_light_travel():
    """F(t - R)/rho solves the shifted wave equation, and the derivative along the outgoing ray is -1/R times it."""
    h = 1e-3; F = lambda u: np.sin(3*u) + .5; b = SHIFT; rho = lambda x: np.sqrt((x@b)**2 + (1 - b@b)*(x@x))
    f = lambda t, x: F(t - light_travel(x, b))/rho(x); E4 = np.eye(4)*h; worst = [0, 0, 0]
    for x in np.random.default_rng(1).uniform(-1, 1, (20, 3)):
        y = np.r_[.3, x]; u = lambda d: f((y + d)[0], (y + d)[1:])
        two = np.array([[(u(E4[i] + E4[j]) - u(E4[i] - E4[j]) - u(E4[j] - E4[i]) + u(-E4[i] - E4[j]))/(4*h*h) for j in range(4)] for i in range(4)])
        one = np.array([(u(E4[i]) - u(-E4[i]))/(2*h) for i in range(4)]); g, gi = flat(b); R = light_travel(x, b); k = (x + b*R)/R; d = np.r_[1., k - b]
        worst = np.maximum(worst, [abs((gi*two).sum())/abs(two).max(), abs(d@one + u(0*y)/R)/abs(one).max(), abs(k@k - 1)])
    print('light travel: wave equation %.0e, derivative along the ray %.0e, length of k %.0e' % tuple(worst))


def parts_of(k):
    """conditions() with the 1/r in condition k only (and no derivative), for d A / d(1/r of condition k)."""
    def f(nn, r, d1, p, beta, form):
        one = plain(nn, r, d1, 0*p, beta, 0); full = plain(nn, r, 0*d1, p, beta, 1)
        N = len(r); g, gi = flat(beta); u = np.zeros((N, 4)); u[:, 1:] = nn; t = np.tile(np.r_[1., -beta], (N, 1)); d, m = t+u, t-u; dl, ml = d@g, m@g
        o = lambda a, b: e('na,nb->nab', a, b); s2 = lambda a: a + a.transpose(0, 2, 1)
        L = p/r[:, None, None]; v = e('nab,nb->na', L, d); vd, vm = (e('na,na->n', v, q)[:, None, None] for q in (d, m)); P = g + o(t@g, t@g) - o(u@g, u@g); vA = e('nca,nc->na', e('ac,ncb->nab', gi, P), v)
        piece = [vd*o(ml, ml), vm*s2(o(ml, dl)), s2(o(ml, vA))]; piece.append(full - sum(piece)); return one + sum(piece[j] for j in k)
    return f


A, X, h, _ = build(n, 1, g0, SHIFT); lam, res, v, _ = arnoldi(A, h, k=3, courant=.1); z = v[:, 0]; z = z/z[np.argmax(abs(z))]
lt, rt, w, _ = arnoldi(A.T.tocsr(), h, k=3, courant=.1); w = w[:, 0].conj(); print('rate %.5f, by the left vector %.5f, residuals %.0e %.0e' % (lam[0].real, lt[0].real, res[0], rt[0]))
z = z.real; w = w.real; wz = w@z; share = lambda B: w@(B@z)/wz
penalty.conditions = parts_of([]); A0 = build(n, 1, g0, SHIFT)[0]; total = 0
for k, name in enumerate(NAMES):
    penalty.conditions = parts_of([k]); q = share(build(n, 1, g0, SHIFT)[0] - A0); total += q; print('   1/r in the condition on %-10s gives %+.4f' % (name, q))
print('   together %+.4f; the rest of the matrix %+.4f' % (total, share(A0))); penalty.conditions = plain
check_light_travel()
def with_R(nn, r, d1, p, beta, form):
    a = int(np.argmax(abs(nn[0]))); side = nn[0, a]; return plain(nn, light_travel(X[np.abs(X[:, a]-side) < 1e-9], beta), d1, p, beta, 1)
penalty.conditions = with_R; print('   1/R in place of 1/r, first order: %+.4f' % share(build(n, 1, g0, SHIFT)[0] - A)); penalty.conditions = plain
Z = z[:10*n**3].reshape(10, -1); g, gi = flat(SHIFT); G = np.zeros((n**3, 4, 4))
for k, (a, b) in enumerate(PAIRS): G[:, a, b] = G[:, b, a] = Z[k]
for a in range(3):
    for side in (1, -1):
        at = np.abs(X[:, a]-side) < 1e-9; u = np.zeros(4); u[a+1] = side; t = np.r_[1., -SHIFT]; d, m = t+u, t-u; T = np.eye(4)[[q for q in (1, 2, 3) if q != a+1]]
        H = G[at]; c = lambda p, q: e('nab,a,b->n', H, p, q); rms = lambda *y: np.sqrt(sum((i**2).mean() for i in y)); tr = c(T[0], T[0]) + c(T[1], T[1])
        print('face %s%s  dd %.2e dm %.2e mm %.2e dA %.2e mA %.2e trace %.2e TT %.2e' % ('+-'[side < 0], 'xyz'[a], rms(c(d, d)), rms(c(d, m)), rms(c(m, m)), rms(c(d, T[0]), c(d, T[1])), rms(c(m, T[0]), c(m, T[1])), rms(tr), rms(c(T[0], T[0])-tr/2, c(T[0], T[1]))))
mid = np.argmin((X**2).sum(1)); print('at the centre, tt tx ty tz xx xy xz yy yz zz:', np.round(Z[:, mid], 3)); print('mean over the cube                          :', np.round(Z.mean(1), 3)); print('spread over the cube                        :', np.round(Z.std(1), 3))
D1 = operators(n, h)[0]; d1 = np.zeros((n**3, 4, 4, 4)); d1[:, 0] = lam[0].real*G
for a in range(3): d1[:, a+1] = np.moveaxis(np.tensordot(D1, G.reshape(n, n, n, 4, 4), (1, a)), 0, a).reshape(-1, 4, 4)
C = constraint(gi, d1); ins = np.abs(X).max(1) < 1-1.5*h; print('constraints inside %.1e, at the faces %.1e, first derivatives inside %.1e' % tuple(np.sqrt((q**2).reshape(len(q), -1).sum(1).mean()) for q in (C[ins], C[~ins], d1[ins])))


# the penalty itself, shared out by the condition that is not met and by face (s_ab - S psi_ab, condition by condition)
N = n**3; beta = SHIFT; lam0 = lam[0].real; q, W = z[10*N:].reshape(10, N), w[10*N:].reshape(10, N); S1, H = operators(n, h)[3], operators(n, h)[2]; U = z[:10*N].reshape(10, n, n, n)
SYM = np.array([[PAIRS.index((min(a, b), max(a, b))) for b in range(4)] for a in range(4)]); full = lambda u: np.moveaxis(u[SYM], -1, 0)
along = lambda M, a: np.moveaxis(np.tensordot(M, U, (1, a+1)), 0, a+1).reshape(10, N)
SPLIT = ['d^a d^b h', 'h_dm', 'h_dA', 'wave', 'C_d (trace)', 'C_m (mm)', 'C_A (mA)']; table = np.zeros((6, 7))


def pieces(nn, r, d1, p):
    """The seven parts of conditions(), which do not overlap; form 1."""
    o = lambda a, b: e('na,nb->nab', a, b); s2 = lambda a: a + a.transpose(0, 2, 1); K = len(r)
    u = np.zeros((K, 4)); u[:, 1:] = nn; t = np.tile(np.r_[1., -beta], (K, 1)); d, m = t+u, t-u; dl, ml = d@g, m@g; P = g + o(t@g, t@g) - o(u@g, u@g); mix = e('ac,ncb->nab', gi, P); Pu = e('nab,bc->nac', mix, gi)
    C = constraint(gi, d1); L = e('nc,ncab->nab', d, d1) + p/r[:, None, None]; v = e('nab,nb->na', L, d); b = e('nca,ncd,ndb->nab', mix, L, mix)
    vd, vm, Cd, Cm = (e('na,na->n', a, b)[:, None, None] for a, b in ((v, d), (v, m), (C, d), (C, m))); vA, CA = e('nca,nc->na', mix, v), e('nca,nc->na', mix, C)
    return [vd*o(ml, ml), vm*s2(o(ml, dl)), s2(o(ml, vA)), b - .5*P*e('nab,nab->n', Pu, b)[:, None, None], P*Cd, Cm*o(dl, dl), s2(o(dl, CA))]


for f in range(6):
    a, side = f//2, 1 - 2*(f % 2); at = np.where(np.abs(X[:, a]-side) < 1e-9)[0]; M = len(at); r = np.sqrt((X[at]**2).sum(1)); nn = np.zeros((M, 3)); nn[:, a] = side; J = np.zeros((M, 10, 10))
    d1 = np.stack([full(q)[at]] + [full(along(S1 if c == a else D1, c))[at] for c in range(3)], 1); pc = pieces(nn, r, d1, G[at]); assert abs(sum(pc) - plain(nn, r, d1, G[at], beta, 1)).max() < 1e-12
    for k, (i, j) in enumerate(PAIRS): one = np.zeros((M, 4, 4, 4)); one[:, a+1, [i, j], [j, i]] = 1; J[:, :, k] = ten(plain(nn, r, one, np.zeros((M, 4, 4)), beta, 1))
    for k, T in enumerate(pc): table[f, k] = side*(1 - beta[a]**2)/H[0]*(W[:, at].T*-np.linalg.solve(J, ten(T)[:, :, None])[:, :, 0]).sum()/wz
print('the penalty by condition:', ', '.join(SPLIT))
for f in range(6): print('   face %s%s' % ('+-'[f % 2], 'xyz'[f//2]), np.round(table[f], 3))
print('   together', np.round(table.sum(0), 3), '; all %.4f, the rest of the matrix %.4f' % (table.sum(), lam0 - table.sum()))
