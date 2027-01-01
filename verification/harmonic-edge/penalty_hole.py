"""S-1 with a shift that points outwards on all six faces and falls like 1/r, as at the edge of a hole (part A of the limited option in PLAN.md).
python3 penalty_hole.py same | python3 penalty_hole.py vector FILE | python3 penalty_hole.py POINTS GAMMA0 B
vector: numbers for a test of the Rust code. same: with a constant shift the matrix must be that of penalty.py. B: the shift on the middle of a face; GAMMA0 and rates in 1/(half width); GAMMA0 as h3.2 means gamma0 h = 3.2."""
import sys, time
from penalty import *
import penalty


def outwards(b):
    """beta^i = b x^i/r^2 for r >= 1 (every point of the edge), b x^i (2 - r^2) within: value and first derivative join at r = 1, at most 1.09 b."""
    def f(X): r2 = (X**2).sum(1); return b*X*np.where(r2 >= 1, 1/np.maximum(r2, 1), 2 - r2)[:, None]
    return f


def conditions(n, r, d1, p, beta):
    """conditions() of penalty.py with form 1 and a shift of its own, beta (N,3), at every point."""
    N = len(r); G = np.array([flat(b) for b in beta]); g, gi = G[:, 0], G[:, 1]; nn = np.zeros((N, 4)); nn[:, 1:] = n; t = np.c_[np.ones(N), -beta]; d, m = t + nn, t - nn
    o = lambda a, b: e('na,nb->nab', a, b); s2 = lambda a: a + a.transpose(0, 2, 1); low = lambda a: e('na,nab->nb', a, g); dot = lambda a, b: e('na,na->n', a, b)[:, None, None]
    dl, ml = low(d), low(m); P = g + o(low(t), low(t)) - o(low(nn), low(nn)); mix = gi@P; Pu = mix@gi
    C = e('nbc,nabc->na', gi, corner.christoffel(d1)); L = e('nc,ncab->nab', d, d1) + p/r[:, None, None]; v = e('nab,nb->na', L, d)
    b = e('nca,ncd,ndb->nab', mix, L, mix); vA, CA = e('nca,nc->na', mix, v), e('nca,nc->na', mix, C)
    return dot(v, d)*o(ml, ml) + dot(v, m)*s2(o(ml, dl)) + s2(o(ml, vA)) + dot(C, m)*o(dl, dl) + s2(o(dl, CA)) + P*dot(C, d) + b - .5*P*e('nab,nab->n', Pu, b)[:, None, None]


def build(n, g0, field, sig=.1):
    """The matrix of penalty.build, form 1, with the coefficients of every point taken from the flat metric with that point's shift; derivatives of the shift are left out."""
    h = 2/(n-1); x = np.linspace(-1, 1, n); D1, D2, H, S1, KO = operators(n, h); I = sp.identity(n); N = n**3; E = sp.identity(N).tocsr(); ten_ = sp.identity(10)
    on = lambda a, M: sp.kron(sp.kron(*[sp.csr_matrix(M) if b == a else I for b in range(2)]), sp.csr_matrix(M) if a == 2 else I).tocsr()
    F = [on(a, D1) for a in range(3)]; S = {(a, b): on(a, D2) if a == b else F[a]@F[b] for a in range(3) for b in range(a, 3)}; KK = sum(on(a, KO) for a in range(3))*sig/(64*h)
    X = np.stack([q.ravel() for q in np.meshgrid(x, x, x, indexing='ij')], 1); beta = field(X); G = np.array([flat(b) for b in beta]); g, gi = G[:, 0], G[:, 1]; D = lambda v: sp.diags(v)
    psi = sum(D(gi[:, a+1, b+1]*(1 if a == b else 2))@S[a, b] for a, b in S); mixed = sum(D(2*beta[:, a])@F[a] for a in range(3)); tl = np.array([-1., 0, 0, 0]); t = np.c_[np.ones(N), -beta]
    low = [sp.kron(ten_, psi), sp.kron(ten_, mixed + KK)]
    if g0:
        for c in range(4):
            part = []
            for k, (i, j) in enumerate(PAIRS):
                u = np.zeros((4, 4, 4)); u[c, [i, j], [j, i]] = 1; Ga = corner.christoffel(u[None])[0]; C = e('nbc,abc->na', gi, Ga); q = np.broadcast_to(tl, (N, 4))
                part.append(ten(-g0*(e('na,nb->nab', q, C) + e('na,nb->nba', q, C) - g*e('na,na->n', C, t)[:, None, None])))
            B = sp.bmat([[D(part[k][:, l]) for k in range(10)] for l in range(10)]).tocsr()
            low[0 if c else 1] = low[0 if c else 1] + (B if c == 0 else B@sp.kron(ten_, F[c-1]))
    worst = 0.
    for a in range(3):
        for side in (-1, 1):
            idx = np.where(np.abs(X[:, a] - side) < 1e-9)[0]; M = len(idx); r = np.sqrt((X[idx]**2).sum(1)); nn = np.zeros((M, 3)); nn[:, a] = side; be = beta[idx]; co = np.zeros((M, 10, 50))
            for k, (u, v) in enumerate(PAIRS):
                for c in range(4):
                    d1 = np.zeros((M, 4, 4, 4)); d1[:, c, [u, v], [v, u]] = 1; co[:, :, 10*c+k] = ten(conditions(nn, r, d1, np.zeros((M, 4, 4)), be))
                p = np.zeros((M, 4, 4)); p[:, [u, v], [v, u]] = 1; co[:, :, 40+k] = ten(conditions(nn, r, np.zeros((M, 4, 4, 4)), p, be))
            J = co[:, :, 10*(a+1):10*(a+1)+10]; worst = max(worst, np.linalg.cond(J).max()); s = -np.linalg.solve(J, co); s[:, :, 10*(a+1):10*(a+1)+10] = 0
            R = E[idx]; w = side*(1 - be[:, a]**2)/H[0]; both = lambda u, v: sp.hstack([sp.kron(ten_, R@u), sp.kron(ten_, R@v)]); O = sp.csr_matrix((N, N))
            given = sp.vstack([both(O, E)] + [both(F[c], O) for c in range(3)] + [both(E, O)]).tocsr()
            i, k, j = np.nonzero(np.abs(s) > 1e-13); add = (sp.csr_matrix((w[i]*s[i, k, j], (k*N + idx[i], j*M + i)), (10*N, 50*M))@given).tocsc()
            low[0] = low[0] + add[:, :10*N] - sp.kron(ten_, R.T@D(w)@R@on(a, S1)); low[1] = low[1] + add[:, 10*N:]
    A = sp.bmat([[sp.kron(ten_, KK), sp.identity(10*N)], low]).tocsr(); A.data[np.abs(A.data) < 1e-12] = 0; A.eliminate_zeros()
    return A, X, h, worst


if __name__ == "__main__":
    if sys.argv[1] == 'same':
        for g0, b in ((0., SHIFT), (1., SHIFT), (32., .16*SHIFT)):
            A, B = build(9, g0, lambda X: np.tile(b, (len(X), 1)))[0], penalty.build(9, 1, g0, b)[0]; print('constant shift, gamma0 %g: largest difference from penalty.py %.0e of %.0e' % (g0, abs(A-B).max(), abs(B).max()))
        n = 9; A = build(n, 1., outwards(.5))[0]   # the symmetries of the cube are kept: what classes() spreads stays in its class
        print('left over outside the symmetry classes: %.0e' % max(abs(A@S - S@(R@A@S)).max() for _, S, R in classes(n))); sys.exit()
    if sys.argv[1] == 'vector':   # (for the_rates_are_those_of_the_matrix in solver/tests/harmonic_edge.rs)
        A = penalty.build(11, 1, 1., SHIFT)[0]; z = np.random.default_rng(7).uniform(-1, 1, A.shape[0]); np.concatenate([z, A@z]).tofile(sys.argv[2]); sys.exit()
    n, b = int(sys.argv[1]), float(sys.argv[3]); g0 = float(sys.argv[2][1:])*(n-1)/2 if sys.argv[2][0] == 'h' else float(sys.argv[2]); t0 = time.time(); A, X, h, worst = build(n, g0, outwards(b))
    fast = abs(sp.linalg.eigs(A, k=1, which='LM', tol=1e-2, return_eigenvectors=False))[0]; courant = min(.25, 2.4/fast/h); best = -9
    print('S-1, shift outwards', b, n, 'points, gamma0', g0, 'fastest decay %.1f / spacing, steps of %.3f spacings, condition number %.1f' % (fast*h, courant, worst), flush=True)
    for par, S, R in classes(n):
        w, res, _, c = arnoldi((R@A@S).tocsr(), h, courant=courant); best = max(best, w[0].real)
        print('  ', par, np.round(w[:4], 5), 'residuals up to %.0e, %.0f s' % (res.max(), time.time()-t0), flush=True)
    print('   largest real part %.5f %s' % (best, 'MISSED' if best > 1e-3 else 'met'), flush=True)
