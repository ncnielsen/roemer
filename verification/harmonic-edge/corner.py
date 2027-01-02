"""Check E of PLAN.md: conditions for the edges and corners of a cube, on flat space with a constant shift, linearised, as one sparse matrix.
python3 corner.py CONDITION POINTS GAMMA0 SHIFT(0|1) [dense|arnoldi]; CONDITION: old, a, b, c (the plan's E-a to E-c), or ray:S (its E1)."""
import sys, time
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sl, scipy.linalg as la
from cube import stencils, SYM, PAIRS
from cube_scalar import half
e = np.einsum
SHIFT = np.array([.3, .2, .1])
SECOND = [(c, f) for c in range(4) for f in range(c, 4)]


def flat(beta):
    g = np.diag([-1. + beta@beta, 1, 1, 1]); g[0, 1:] = g[1:, 0] = beta
    return g, np.linalg.inv(g)


def christoffel(d1): return .5*(e('nbac->nabc', d1) + e('ncab->nabc', d1) - d1)


def constraint(gi, d1): return e('bc,nabc->na', gi, christoffel(d1))


def residual(n, r, dd, d1, p, beta, g0, gauge, wave):
    """D_ab of section 4 of the specification, zero if and only if every condition holds; n (N,3) of length one."""
    N = len(r); g, gi = flat(beta); nn = np.zeros((N, 4)); nn[:, 1:] = n; t = np.tile(np.r_[1., -beta], (N, 1))
    d, m = t + nn, t - nn; dl, ml, tl, nl = d@g, m@g, t@g, nn@g
    P = g + e('na,nb->nab', tl, tl) - e('na,nb->nab', nl, nl); mix = e('ac,ncb->nab', gi, P); Pu = e('nab,bc->nac', mix, gi)
    Gam = christoffel(d1); dG = .5*(e('ncbae->ncabe', dd) + e('nceab->ncabe', dd) - dd)
    C = e('bc,nabc->na', gi, Gam); dC = e('be,ncabe->nca', gi, dG)
    K = e('nc,nca->na', d, dC) + C/r[:, None] + .5*g0*(C - tl*e('na,na->n', d, C)[:, None])
    coord = lambda: -(e('nc,ne,nceab->nab', d, d, dd) + (4/r)[:, None, None]*e('nc,ncab->nab', d, d1) + (2/r**2)[:, None, None]*p)
    if gauge == 'metric':
        gg = e('nab,nb->na', coord(), d)
    else:
        b = -(e('nc,ne,nb,nbace->na', d, d, d, dG) + (3/r)[:, None]*e('nc,ne,nace->na', d, d, Gam))
        gg = b - .5*ml*e('na,na->n', b, d)[:, None]
    TT = lambda S: (lambda b: b - .5*P*e('nab,nab->n', Pu, b)[:, None, None])(e('nca,ncd,ndb->nab', mix, S, mix))
    if wave == 'metric':
        W = TT(coord())
    else:
        R = .5*(e('ncbae->nacbe', dd) + e('naecb->nacbe', dd) - e('nabce->nacbe', dd) - e('nceab->nacbe', dd)); W = 2*TT(e('nacbe,nc,ne->nab', R, d, d))
    dot = lambda a, b: e('na,na->n', a, b)[:, None, None]; o = lambda a, b: e('na,nb->nab', a, b); s2 = lambda a: a + a.transpose(0, 2, 1)
    gP, KP = e('nca,nc->na', mix, gg), e('nca,nc->na', mix, K)
    return .25*(dot(gg, d)*o(ml, ml) + dot(gg, m)*s2(o(ml, dl)) + 2*dot(K, m)*o(dl, dl)) - .5*s2(o(ml, gP)) - s2(o(dl, KP)) + P*dot(K, d) + W


def ten(D): return np.stack([D[:, a, b] for a, b in PAIRS], 1)


def coefficients(n, r, **kw):
    """(N, 10, 150): the ten numbers of residual() for each second derivative (10 x 10), first derivative (4 x 10) and value (10)."""
    N = len(r); out = np.zeros((N, 10, 150)); k = 0
    zero = lambda: (np.zeros((N, 4, 4, 4, 4)), np.zeros((N, 4, 4, 4)), np.zeros((N, 4, 4)))
    for c, f in SECOND:
        for a, b in PAIRS:
            z = zero(); z[0][:, [c, f, c, f], [f, c, f, c], [a, a, b, b], [b, b, a, a]] = 1
            out[:, :, k] = ten(residual(n, r, *z, **kw)); k += 1
    for c in range(4):
        for a, b in PAIRS:
            z = zero(); z[1][:, c, [a, b], [b, a]] = 1; out[:, :, k] = ten(residual(n, r, *z, **kw)); k += 1
    for a, b in PAIRS:
        z = zero(); z[2][:, [a, b], [b, a]] = 1; out[:, :, k] = ten(residual(n, r, *z, **kw)); k += 1
    return out


def changes(Xe, beta, g0, condition, h):
    """(M, 10, 150): what the edge adds to d_t Q."""
    r = np.sqrt((Xe**2).sum(1)); M = len(r); on = np.abs(np.abs(Xe) - 1) < 1e-9
    gauge, wave = dict(old=('metric', 'weyl'), a=('metric', 'metric'), b=('rays', 'weyl'), c=('rays', 'weyl')).get(condition, ('metric', 'weyl'))
    kw = dict(beta=beta, g0=g0, gauge=gauge, wave=wave)
    if condition in ('old', 'b'):
        n = Xe/r[:, None]; return .5*(1 + n@beta)[:, None, None]*coefficients(n, r, **kw)
    if condition.startswith('ray'):
        s = float(condition.split(':')[1]); far = (on & (Xe < 0)).any(1); n = Xe/r[:, None]
        out = np.zeros((M, 10, 150)); Y = Xe + s; near = ~far
        rs = np.sqrt((Y**2).sum(1)); out[near] = .5*coefficients(Y[near]/rs[near][:, None], rs[near], **kw)
        x = np.concatenate([np.ones((M, 1)), n], 1)                          # the scalar condition for every component
        for j, (c, f) in enumerate(SECOND):
            for k in range(10): out[far, k, 10*j + k] = -.5*(x[far, c]*x[far, f]*(1 if c == f else 2))
        for c in range(4):
            for k in range(10): out[far, k, 100 + 10*c + k] = -.5*4/r[far]*x[far, c]
        for k in range(10): out[far, k, 140 + k] = -.5*2/r[far]**2
        return out
    out = np.zeros((M, 10, 150)); which = on@np.array([1, 2, 4]); index = {cf: i for i, cf in enumerate(SECOND)}; worst = 0.
    for w in np.unique(which):
        at = np.where(which == w)[0]; axes = [a for a in range(3) if w >> a & 1]; L = len(at)
        normals = []
        for a in axes:
            n = np.zeros((L, 3)); n[:, a] = np.sign(Xe[at, a]); normals.append(n)
        R = [coefficients(n, r[at], **kw) for n in normals]                     # residual of each face
        b2 = [1 - (n@beta)**2 for n in normals]
        J = np.zeros((L, 10*len(axes), 10*len(axes)))
        for i in range(len(axes)):
            for j, a in enumerate(axes):
                J[:, 10*i:10*i+10, 10*j:10*j+10] = R[i][:, :, 10*index[a+1, a+1]:][:, :, :10] + b2[j][:, None, None]*R[i][:, :, :10]
        worst = max(worst, np.linalg.cond(J).max())
        y = -np.linalg.solve(J, np.concatenate(R, 1))
        out[at] = sum(b2[j][:, None, None]*y[:, 10*j:10*j+10] for j in range(len(axes)))
    print('largest condition number of the equations solved together: %.1f' % worst, flush=True)
    return out


def build(n, condition, g0=0., beta=np.zeros(3), sig=.1, second=None):
    h = 2/(n-1); x = np.linspace(-1, 1, n); D1, D2, KO = map(sp.csr_matrix, stencils(n, h)); I = sp.identity(n); N = n**3
    on = lambda a, M: sp.kron(sp.kron(*[M if b == a else I for b in range(2)]), M if a == 2 else I).tocsr()
    F = [on(a, D1) for a in range(3)]; E = sp.identity(N).tocsr(); O = sp.csr_matrix((N, N))
    S = {(a, b): on(a, D2) if a == b else F[a]@F[b] for a in range(3) for b in range(a, 3)}
    KK = sum(on(a, KO) for a in range(3))*sig/(64*h); gi = flat(beta)[1]; g = flat(beta)[0]
    # the equations of every component
    psi = sum((gi[a+1, b+1]*(1 if a == b else 2))*S[a, b] for a, b in S); mixed = sum(2*beta[a]*F[a] for a in range(3))
    unit = np.zeros((40, 4, 4, 4))
    for c in range(4):
        for k, (a, b) in enumerate(PAIRS): unit[10*c+k, c, [a, b], [b, a]] = 1
    C = constraint(gi, unit); tl = np.array([-1., 0, 0, 0]); t = np.r_[1., -beta]
    damp = ten(-g0*(e('a,nb->nab', tl, C) + e('a,nb->nba', tl, C) - e('ab,n->nab', g, C@t)))      # (40, 10)
    block = lambda c: sp.csr_matrix(damp[10*c:10*c+10].T)
    top = sp.hstack([sp.kron(sp.identity(10), KK), sp.identity(10*N)])
    eqs = sp.hstack([sp.kron(sp.identity(10), psi) + sum(sp.kron(block(a+1), F[a]) for a in range(3)), sp.kron(sp.identity(10), mixed) + sp.kron(block(0), E)]).tocsr()
    X = np.stack([q.ravel() for q in np.meshgrid(x, x, x, indexing='ij')], 1); idx = np.where(np.abs(X).max(1) > 1 - .5*h)[0]; M = len(idx)
    co = changes(X[idx], beta, g0, condition, h)
    R = E[idx]; ten_ = sp.identity(10); both = lambda a, b: sp.hstack([sp.kron(ten_, R@a), sp.kron(ten_, R@b)])
    rows = [eqs[(np.arange(10)[:, None]*N + idx).ravel()]] + [both(O, F[f-1]) if c == 0 else both(S[c-1, f-1], O) for c, f in SECOND[1:]]
    rows += [both(O, E)] + [both(F[a], O) for a in range(3)] + [both(E, O)]
    given = sp.vstack(rows).tocsr()                                            # input j of point i at j M + i
    i, k, j = np.nonzero(np.abs(co) > 1e-13)
    gather = sp.csr_matrix((co[i, k, j], (k*N + idx[i], j*M + i)), (10*N, 150*M))
    A = sp.vstack([top, eqs + gather@given + sp.hstack([sp.csr_matrix((10*N, 10*N)), sp.kron(sp.identity(10), KK)])]).tocsr()
    A.data[np.abs(A.data) < 1e-13] = 0; A.eliminate_zeros()
    return A, X, h


def classes(n):
    """The four kinds of symmetry under x -> -x, y -> -y, z -> -z that are not the same after a rotation: (spread, pick)."""
    for par in ((0, 0, 0), (1, 0, 0), (1, 1, 0), (1, 1, 1)):
        S, R = [], []
        for a, b in PAIRS:
            q = [half(n, (par[i] + (a == i+1) + (b == i+1)) % 2) for i in range(3)]
            S.append(sp.kron(sp.kron(sp.csr_matrix(q[0][0]), sp.csr_matrix(q[1][0])), sp.csr_matrix(q[2][0])))
            R.append(sp.kron(sp.kron(sp.csr_matrix(q[0][1]), sp.csr_matrix(q[1][1])), sp.csr_matrix(q[2][1])))
        S, R = sp.block_diag(S), sp.block_diag(R); yield par, sp.block_diag([S, S]).tocsr(), sp.block_diag([R, R]).tocsr()


def arnoldi(A, h, k=6, T=3., tol=1e-7, ncv=60, courant=.25):
    """Eigenvalues with the largest growth in time T by Runge-Kutta steps, each put right with the matrix itself; (values, residuals, vectors)."""
    dt = courant*h; m = round(T/dt); rng = np.random.default_rng(1); count = [0]
    def prop(v):
        count[0] += 1; v = v.reshape(-1)
        for _ in range(m):
            a = A@v; b = A@a; c = A@b; d = A@c; v = v + dt*a + dt**2/2*b + dt**3/6*c + dt**4/24*d
        return v
    try: w, v = sl.eigs(sl.LinearOperator(A.shape, prop, dtype=float), k=k, ncv=ncv, tol=tol, v0=rng.normal(size=A.shape[0]), maxiter=40)
    except sl.ArpackNoConvergence as x: w, v = x.eigenvalues, x.eigenvectors; print('   not all converged:', len(w))
    lam = np.array([np.vdot(u, A@u)/np.vdot(u, u) for u in v.T]); res = np.array([np.linalg.norm(A@u - l*u)/np.linalg.norm(u) for u, l in zip(v.T, lam)])
    if len(res) and res.max() > 1e-4: print('   NOT SOLVED: residual %.0e' % res.max()); lam = lam + np.inf
    i = np.argsort(-lam.real); return lam[i], res[i], v[:, i], count[0]


if __name__ == "__main__":
    condition, n, g0, shifted = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), sys.argv[4] == '1'
    how = sys.argv[5] if len(sys.argv) > 5 else 'arnoldi'; t0 = time.time()
    A, X, h = build(n, condition, g0, SHIFT*shifted); print(condition, n, 'points, gamma0', g0, 'shift', shifted, how, 'nnz %.1e' % A.nnz, 'built in %.0f s' % (time.time()-t0), flush=True)
    parts = [((), None, None)] if shifted or condition.startswith('ray') else classes(n); best = -9
    for par, S, R in parts:
        B = A if S is None else (R@A@S).tocsr()
        if how == 'dense': w = la.eigvals(B.toarray(), check_finite=False); w = w[np.argsort(-w.real)]; extra = 'rate above -1e-6: %d' % (w.real > -1e-6).sum()
        else: w, res, _, c = arnoldi(B, h); extra = 'residuals up to %.0e, %d steps of 3' % (res.max(), c) if len(res) else 'nothing'
        best = max(best, w[0].real); print('  ', par, np.round(w[:6], 5), extra, '%.0f s' % (time.time()-t0), flush=True)
    print('   largest real part %.5f %s' % (best, 'MISSED' if best > 1e-3 else 'met'), flush=True)
