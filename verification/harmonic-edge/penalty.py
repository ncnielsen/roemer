"""Section 11 of the specification: summation by parts with a penalty, in the linear matrix of corner.py.
python3 penalty.py operators | python3 penalty.py FORM POINTS GAMMA0 SHIFT [dense|arnoldi]; SHIFT times (0.3, 0.2, 0.1); FORM 1 (with 1/r) or 0; a number between them takes that part of 1/r."""
import sys, time
import numpy as np, scipy.sparse as sp, scipy.linalg as la
import corner
from corner import PAIRS, SHIFT, flat, constraint, ten, classes, arnoldi, e


def operators(n, h):
    """D1, D2, the norm H, the edge's derivative S (rows 0 and n-1), and the dissipation -H^-1 D^T D h, D the third differences."""
    H = np.ones(n); H[:4] = H[:-5:-1] = np.array([17, 59, 43, 49])/48
    D1 = np.zeros((n, n)); D2 = np.zeros((n, n)); S = np.zeros((n, n))
    for i in range(4, n-4): D1[i, i-2:i+3] = np.array([1, -8, 0, 8, -1])/12; D2[i, i-2:i+3] = np.array([-1, 16, -30, 16, -1])/12
    q = [[-24/17, 59/34, -4/17, -3/34, 0, 0], [-1/2, 0, 1/2, 0, 0, 0], [4/43, -59/86, 0, 59/86, -4/43, 0], [3/98, 0, -59/98, 0, 32/49, -4/49]]
    p = [[2, -5, 4, -1, 0, 0], [1, -2, 1, 0, 0, 0], [-4/43, 59/43, -110/43, 59/43, -4/43, 0], [-1/49, 0, 59/49, -118/49, 64/49, -4/49]]
    D1[:4, :6] = q; D2[:4, :6] = p; D1[n-4:, n-6:] = -np.array(q)[::-1, ::-1]; D2[n-4:, n-6:] = np.array(p)[::-1, ::-1]
    S[0, :4] = [-11/6, 3, -3/2, 1/3]; S[n-1, n-4:] = [-1/3, 3/2, -3, 11/6]
    T = np.zeros((n-3, n))
    for j in range(n-3): T[j, j:j+4] = [-1, 3, -3, 1]
    return D1/h, D2/h**2, H*h, S/h, -np.diag(1/H)@T.T@T


def check_operators():
    n = 17; h = 1/(n-1); D1, D2, H, S, KO = operators(n, h); x = np.linspace(0, 1, n); H = np.diag(H); B = np.zeros((n, n)); B[0, 0], B[-1, -1] = -1, 1
    G = H@D1; print('first derivative, by parts: %.0e' % abs(G + G.T - B).max())
    M = B@S - H@D2; print('second derivative: M not symmetric by %.0e, least eigenvalue %.0e' % (abs(M - M.T).max(), la.eigvalsh(M)[0]))
    W = M - D1.T@H@D1; print('M less the one of D1 twice: least eigenvalue %.1e' % la.eigvalsh((W+W.T)/2)[0])
    for k in range(5): print('degree', k, 'errors of D1, D2 (first 4 points, inside), S: %.0e %.0e, %.0e %.0e, %.0e' % (*(abs(v[a]).max() for v in (D1@x**k - k*x**max(k-1, 0), D2@x**k - k*(k-1)*x**max(k-2, 0)) for a in (slice(0, 4), slice(4, n-4))), abs((S@x**k - k*x**max(k-1, 0))[[0, -1]]).max()))
    print('dissipation: largest eigenvalue %.0e' % la.eigvalsh(H@KO)[-1])


def conditions(n, r, d1, p, beta, form):
    """Ten numbers that vanish when every condition holds, as a tensor: C_a, (D + 1/r) of d^b h_ab and of the surface's part without trace."""
    N = len(r); g, gi = flat(beta); nn = np.zeros((N, 4)); nn[:, 1:] = n; t = np.tile(np.r_[1., -beta], (N, 1)); d, m = t + nn, t - nn
    P = g + e('na,nb->nab', t@g, t@g) - e('na,nb->nab', nn@g, nn@g); mix = e('ac,ncb->nab', gi, P); Pu = e('nab,bc->nac', mix, gi)
    C = constraint(gi, d1); L = e('nc,ncab->nab', d, d1) + (form/r)[:, None, None]*p; v = e('nab,nb->na', L, d)
    b = e('nca,ncd,ndb->nab', mix, L, mix); TT = b - .5*P*e('nab,nab->n', Pu, b)[:, None, None]
    o = lambda a, b: e('na,nb->nab', a, b); s2 = lambda a: a + a.transpose(0, 2, 1)
    # (v and C stand in parts that do not overlap: components along m with v, along d and the trace with C)
    dl, ml = d@g, m@g; vd, vm, Cd, Cm = (e('na,na->n', a, b)[:, None, None] for a, b in ((v, d), (v, m), (C, d), (C, m)))
    vA, CA = e('nca,nc->na', mix, v), e('nca,nc->na', mix, C)
    return vd*o(ml, ml) + vm*s2(o(ml, dl)) + s2(o(ml, vA)) + Cm*o(dl, dl) + s2(o(dl, CA)) + P*Cd + TT


def build(n, form, g0=0., beta=np.zeros(3), sig=.1):
    h = 2/(n-1); x = np.linspace(-1, 1, n); D1, D2, H, S1, KO = operators(n, h); I = sp.identity(n); N = n**3; E = sp.identity(N).tocsr(); O = sp.csr_matrix((N, N)); ten_ = sp.identity(10)
    on = lambda a, M: sp.kron(sp.kron(*[sp.csr_matrix(M) if b == a else I for b in range(2)]), sp.csr_matrix(M) if a == 2 else I).tocsr()
    F = [on(a, D1) for a in range(3)]; S = {(a, b): on(a, D2) if a == b else F[a]@F[b] for a in range(3) for b in range(a, 3)}
    KK = sum(on(a, KO) for a in range(3))*sig/(64*h); g, gi = flat(beta)
    psi = sum((gi[a+1, b+1]*(1 if a == b else 2))*S[a, b] for a, b in S); mixed = sum(2*beta[a]*F[a] for a in range(3))
    unit = np.zeros((40, 4, 4, 4))
    for c in range(4):
        for k, (a, b) in enumerate(PAIRS): unit[10*c+k, c, [a, b], [b, a]] = 1
    C = constraint(gi, unit); tl = np.array([-1., 0, 0, 0]); t = np.r_[1., -beta]
    damp = ten(-g0*(e('a,nb->nab', tl, C) + e('a,nb->nba', tl, C) - e('ab,n->nab', g, C@t))); block = lambda c: sp.csr_matrix(damp[10*c:10*c+10].T)
    low = [sp.kron(ten_, psi) + sum(sp.kron(block(a+1), F[a]) for a in range(3)), sp.kron(ten_, mixed + KK) + sp.kron(block(0), E)]
    X = np.stack([q.ravel() for q in np.meshgrid(x, x, x, indexing='ij')], 1); worst = 0.
    for a in range(3):
        for side in (-1, 1):
            idx = np.where(np.abs(X[:, a] - side) < 1e-9)[0]; M = len(idx); r = np.sqrt((X[idx]**2).sum(1)); nn = np.zeros((M, 3)); nn[:, a] = side
            co = np.zeros((M, 10, 50))
            for k, (u, v) in enumerate(PAIRS):
                for c in range(4):
                    d1 = np.zeros((M, 4, 4, 4)); d1[:, c, [u, v], [v, u]] = 1; co[:, :, 10*c+k] = ten(conditions(nn, r, d1, np.zeros((M, 4, 4)), beta, form))
                p = np.zeros((M, 4, 4)); p[:, [u, v], [v, u]] = 1; co[:, :, 40+k] = ten(conditions(nn, r, np.zeros((M, 4, 4, 4)), p, beta, form))
            J = co[:, :, 10*(a+1):10*(a+1)+10]; worst = max(worst, np.linalg.cond(J).max()); s = -np.linalg.solve(J, co); s[:, :, 10*(a+1):10*(a+1)+10] = 0   # d_a psi, asked for
            R = E[idx]; b = beta[a]*side; w = side*(1 - b*b)/H[0]; both = lambda u, v: sp.hstack([sp.kron(ten_, R@u), sp.kron(ten_, R@v)])
            given = sp.vstack([both(O, E)] + [both(F[c], O) for c in range(3)] + [both(E, O)]).tocsr()
            i, k, j = np.nonzero(np.abs(s) > 1e-13); add = (sp.csr_matrix((w*s[i, k, j], (k*N + idx[i], j*M + i)), (10*N, 50*M))@given).tocsc()
            low[0] = low[0] + add[:, :10*N] - w*sp.kron(ten_, R.T@R@on(a, S1)); low[1] = low[1] + add[:, 10*N:]
    A = sp.bmat([[sp.kron(ten_, KK), sp.identity(10*N)], low]).tocsr(); A.data[np.abs(A.data) < 1e-12] = 0; A.eliminate_zeros()
    return A, X, h, worst


if __name__ == "__main__":
    if sys.argv[1] == 'operators': check_operators(); sys.exit()
    form, n, g0, shifted = float(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]); how = sys.argv[5] if len(sys.argv) > 5 else 'arnoldi'; t0 = time.time()
    A, X, h, worst = build(n, form, g0, SHIFT*shifted); print('S-%g' % form, n, 'points, gamma0', g0, 'shift', shifted, how, 'nnz %.1e, condition number of the face equations %.1f, built in %.0f s' % (A.nnz, worst, time.time()-t0), flush=True)
    fast = abs(sp.linalg.eigs(A, k=1, which='LM', tol=1e-2, return_eigenvectors=False))[0]; courant = min(.25, 2.4/fast/h)   # (the penalty is stiff)
    print('   fastest decay %.1f / spacing, steps of %.3f spacings' % (fast*h, courant), flush=True); best = -9
    for par, S, R in ([((), None, None)] if shifted else classes(n)):
        B = A if S is None else (R@A@S).tocsr()
        if how == 'dense': w = la.eigvals(B.toarray(), check_finite=False); w = w[np.argsort(-w.real)]; extra = 'rate above -1e-6: %d' % (w.real > -1e-6).sum()
        else: w, res, _, c = arnoldi(B, h, courant=courant); extra = 'residuals up to %.0e, %d steps of 3' % (res.max(), c)
        best = max(best, w[0].real); print('  ', par, np.round(w[:6], 5), extra, '%.0f s' % (time.time()-t0), flush=True)
    print('   largest real part %.5f %s' % (best, 'MISSED' if best > 1e-3 else 'met'), flush=True)
