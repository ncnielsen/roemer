"""The generalized harmonic equations in spherical symmetry, evaluated on the x axis from the Cartesian ones as printed.

L06 = Lindblom et al. 2006, gr-qc/0512093. C21 = arXiv:2108.02331. Every function takes arrays over r and complex numbers,
so that the derivatives with respect to the fields come from a complex step.

Radial functions of a symmetric tensor S_ab: S_tt = s0, S_ti = s1 n_i, S_ij = s2 n_i n_j + s3 P_ij, n_i = x_i/r, P_ij = d_ij - n_i n_j.
Of Phi_iab: along r the same four (p0..p3), and along the sphere Phi_itj = p4 P_ij, Phi_ijk = p5 (n_j P_ik + n_k P_ij).
First-order state: psi (0:4), Pi (4:8), Phi (8:14). Second-order state: psi (0:4), Q = d_t psi (4:8).
"""
import numpy as np

e = np.einsum
NV = np.array([1.0, 0.0, 0.0])
PP = np.diag([0.0, 1.0, 1.0])
ID = np.eye(4)
# basis tensors on the axis
B2 = np.zeros((4, 4, 4))                 # B2[q] : the q-th radial function of a symmetric tensor
B2[0, 0, 0] = 1
B2[1, 0, 1] = B2[1, 1, 0] = 1
B2[2, 1, 1] = 1
B2[3, 2, 2] = B2[3, 3, 3] = 1
B3 = np.zeros((6, 3, 4, 4))
B3[:4, 0] = B2
for A in (2, 3):
    B3[4, A - 1, 0, A] = B3[4, A - 1, A, 0] = 1
    B3[5, A - 1, 1, A] = B3[5, A - 1, A, 1] = 1


def sym(s):
    return e('nq,qab->nab', s, B2)


def grad(s, ds, r):
    """The six functions of d_i S_ab."""
    return np.stack([ds[:, 0], ds[:, 1], ds[:, 2], ds[:, 3], s[:, 1] / r, (s[:, 2] - s[:, 3]) / r], 1)


def _angular():
    """d_k of the basis tensors of Phi along the sphere, times r: from d_k n_j = P_kj/r."""
    dn, n, P = PP, NV, PP
    dP = -(e('ki,j->kij', P, n) + e('kj,i->kij', P, n))
    out = np.zeros((6, 3, 3, 4, 4))
    s = slice(1, 4)
    out[0, :, :, 0, 0] = dn
    for q, t in ((1, e('ki,j->kij', dn, n) + e('i,kj->kij', n, dn)), (4, dP)):
        out[q, :, :, 0, s] = t
        out[q, :, :, s, 0] = t
    out[2, :, :, s, s] = e('ki,j,l->kijl', dn, n, n) + e('i,kj,l->kijl', n, dn, n) + e('i,j,kl->kijl', n, n, dn)
    out[3, :, :, s, s] = e('ki,jl->kijl', dn, P) + e('i,kjl->kijl', n, dP)
    out[5, :, :, s, s] = e('kj,il->kijl', dn, P) + e('j,kil->kijl', n, dP) + e('kl,ij->kijl', dn, P) + e('l,kij->kijl', n, dP)
    return out


ANG = _angular()


def tens3(p):
    return e('nq,qiab->niab', p, B3)


def dtens3(p, dp, r):
    """d_k Phi_iab, k first."""
    along = e('k,nq,qiab->nkiab', NV, dp, B3)
    return along + e('nq,qkiab->nkiab', p / r[:, None], ANG)


class Split:
    """Lapse, shift, inverse metrics and the unit normal of psi_ab (n, 4, 4)."""

    def __init__(s, psi):
        s.psi = psi
        s.up = np.linalg.inv(psi)
        s.gup = np.linalg.inv(psi[:, 1:, 1:])
        s.shift = e('nij,nj->ni', s.gup, psi[:, 0, 1:])
        s.N = np.sqrt(e('ni,ni->n', s.shift, psi[:, 0, 1:]) - psi[:, 0, 0])
        s.tu = np.concatenate([np.ones_like(s.N)[:, None], -s.shift], 1) / s.N[:, None]
        s.td = np.zeros_like(s.tu)
        s.td[:, 0] = -s.N
        s.mix = e('ab,n->nab', ID, np.ones_like(s.N)) + e('na,nb->nab', s.td, s.tu)   # g_a^b


def christoffel(d4):
    """Gamma_cab from d_c psi_ab (derivative index first), L06 e:Christoffel."""
    return 0.5 * (np.swapaxes(d4, 1, 2) + np.moveaxis(d4, (1, 2, 3), (3, 1, 2)) - d4)


class Hole:
    """The exact hole of mass M, its gauge source, and the damping numbers."""

    def __init__(s, r, M=1.0, g0=lambda r: 0 * r + 1.0, g2=lambda r: 0 * r + 1.0, rho=0.0):
        s.r, s.M = np.asarray(r, float), M
        s.g0, s.g2, s.g1, s.rho = g0(s.r), g2(s.r), -1.0, rho
        h = 1e-40
        s.H = s._source(s.r)
        d = np.imag(s._source(s.r + 1j * h)) / h
        s.dH = np.zeros((len(s.r), 4, 4))           # d_c H_a
        s.dH[:, 1] = d
        s.dH[:, 2, 2] = s.dH[:, 3, 3] = s.H[:, 1] / s.r

    def metric(s, r):
        w, f = 2 * s.M / r, -2 * s.M / r**2
        o = np.zeros_like(r)
        return np.stack([-1 + w, w, 1 + w, o + 1], 1), np.stack([f, f, f, o], 1)

    def _source(s, r):
        q, dq = s.metric(r)
        d4 = np.zeros((len(r), 4, 4, 4), complex)
        d4[:, 1:] = tens3(grad(q, dq, r))
        H = -e('nbc,nabc->na', np.linalg.inv(sym(q)), christoffel(d4))
        return H if np.iscomplexobj(r) else H.real

    def first(s):
        """The exact first-order state and its r derivative (complex step for Pi)."""
        def state(r):
            q, dq = s.metric(r)
            sp = Split(sym(q))
            phi = grad(q, dq, r)
            pi = (sp.shift[:, 0] / sp.N)[:, None] * dq
            return np.concatenate([q, pi, phi], 1)
        h = 1e-40
        return state(s.r), np.imag(state(s.r + 1j * h)) / h

    def second(s):
        q, dq = s.metric(s.r)
        o = np.zeros_like(q)
        dd = dq * (-2 / s.r)[:, None]
        return np.concatenate([q, o], 1), np.concatenate([dq, o], 1), dd


def constraint(H, sp, Pi, Phi):
    """C_a, L06 eq:OneIndexConstraint."""
    return (H + e('nij,nija->na', sp.gup, Phi[:, :, 1:]) + e('nb,nba->na', sp.tu, Pi)
            - 0.5 * e('nai,nbc,nibc->na', sp.mix[:, :, 1:], sp.up, Phi) - 0.5 * sp.td * e('nbc,nbc->n', sp.up, Pi)[:, None])


def _sources(hole, sp, d4, C):
    """-2 nabla_(a H_b) and the damping bracket (C21's rho; zero in L06), without N."""
    G = christoffel(d4)
    nH = hole.dH - e('ncd,ncab,nd->nab', sp.up, G, hole.H)
    tC = e('na,nb->nab', sp.td, C)
    damp = tC + np.swapaxes(tC, 1, 2) - (1 + hole.rho) * sp.psi * e('nc,nc->n', sp.tu, C)[:, None, None]
    return G, -(nH + np.swapaxes(nH, 1, 2)) + hole.g0[:, None, None] * damp


def rhs_first(hole, u, du):
    """d_t of the first-order state: L06 e:psiEvol, e:PiEvol, e:PhiEvol."""
    r, g1, g2 = hole.r, hole.g1, hole.g2[:, None, None]
    psi, Pi, Phi = sym(u[:, :4]), sym(u[:, 4:8]), tens3(u[:, 8:])
    dpsi, dPi = tens3(grad(u[:, :4], du[:, :4], r)), tens3(grad(u[:, 4:8], du[:, 4:8], r))
    dPhi = dtens3(u[:, 8:], du[:, 8:], r)
    sp = Split(psi)
    N, b, gup, up, tu = sp.N[:, None, None], sp.shift, sp.gup, sp.up, sp.tu
    bPhi = e('ni,niab->nab', b, Phi)
    d4 = np.concatenate([(-N * Pi + bPhi)[:, None], Phi], 1)
    C = constraint(hole.H, sp, Pi, Phi)
    G, S = _sources(hole, sp, d4, C)
    ttPi = e('nc,nd,ncd->n', tu, tu, Pi)[:, None, None]
    tpsi = (1 + g1) * e('nk,nkab->nab', b, dpsi) - N * Pi - g1 * bPhi
    tPi = (e('nk,nkab->nab', b, dPi) - N * e('nki,nkiab->nab', gup, dPhi) + g1 * g2 * e('nk,nkab->nab', b, dpsi)
           + 2 * N * (e('ncd,nij,nica,njdb->nab', up, gup, Phi, Phi, optimize=True) - e('ncd,nca,ndb->nab', up, Pi, Pi)
                      - e('ncd,nef,nace,nbdf->nab', up, up, G, G, optimize=True))
           + N * S - 0.5 * N * ttPi * Pi - N * e('nc,nci,nij,njab->nab', tu, Pi[:, :, 1:], gup, Phi, optimize=True) - g1 * g2 * bPhi)
    N3, G2 = N[..., None], g2[..., None]
    tPhi = (e('nk,nkiab->niab', b, dPhi) - N3 * dPi + N3 * G2 * dpsi
            + 0.5 * N3 * e('nc,nd,nicd->ni', tu, tu, Phi)[:, :, None, None] * Pi[:, None]
            + N3 * e('njk,nc,nijc,nkab->niab', gup, tu, Phi[:, :, 1:], Phi, optimize=True) - N3 * G2 * Phi)
    f = lambda T: np.stack([T[:, 0, 0], T[:, 0, 1], T[:, 1, 1], T[:, 2, 2]], 1)
    return np.concatenate([f(tpsi), f(tPi), f(tPhi[:, 0]), tPhi[:, 1, 0, 2][:, None], tPhi[:, 1, 1, 2][:, None]], 1)


def rhs_second(hole, u, du, ddq):
    """d_t Q from L06 e:PretoriusSystem; d_t psi = Q."""
    r = hole.r
    q, dq, Q, dQ = u[:, :4], du[:, :4], u[:, 4:], du[:, 4:]
    sp = Split(sym(q))
    p = grad(q, dq, r)
    dp = np.concatenate([ddq, (dq[:, 1] / r - q[:, 1] / r**2)[:, None], ((dq[:, 2] - dq[:, 3]) / r - (q[:, 2] - q[:, 3]) / r**2)[:, None]], 1)
    Phi, ddpsi, dQt = tens3(p), dtens3(p, dp, r), tens3(grad(Q, dQ, r))
    d4 = np.concatenate([sym(Q)[:, None], Phi], 1)
    up = sp.up
    G = christoffel(d4)
    C = hole.H + e('nbc,nabc->na', up, G)
    _, S = _sources(hole, sp, d4, C)
    R = (S + 2 * (e('ncd,nef,neca,nfdb->nab', up, up, d4, d4, optimize=True) - e('ncd,nef,nace,nbdf->nab', up, up, G, G, optimize=True))
         - 2 * e('ni,niab->nab', up[:, 0, 1:], dQt) - e('nij,nijab->nab', up[:, 1:, 1:], ddpsi)) / up[:, 0, 0][:, None, None]
    return np.concatenate([Q, np.stack([R[:, 0, 0], R[:, 0, 1], R[:, 1, 1], R[:, 2, 2]], 1)], 1)


def constraint_second(hole, u, du):
    d4 = np.concatenate([sym(u[:, 4:])[:, None], tens3(grad(u[:, :4], du[:, :4], hole.r))], 1)
    C = hole.H + e('nbc,nabc->na', np.linalg.inv(sym(u[:, :4])), christoffel(d4))
    return C[:, :2]


def constraints_first(hole, u, du):
    """C_a, F_a, C_ia (L06 eq:TimeDerivOfOneIndexConstraint, eq:TwoIndexConstraint), C_iab and C_ijab on the axis."""
    r, g2 = hole.r, hole.g2
    psi, Pi, Phi = sym(u[:, :4]), sym(u[:, 4:8]), tens3(u[:, 8:])
    dpsi, dPi = tens3(grad(u[:, :4], du[:, :4], r)), tens3(grad(u[:, 4:8], du[:, 4:8], r))
    dPhi = dtens3(u[:, 8:], du[:, 8:], r)
    sp = Split(psi)
    g, U, t, td, m, H, dH = sp.gup, sp.up, sp.tu, sp.td, sp.mix[:, :, 1:], hole.H, hole.dH[:, 1:]
    Hs, dHs = H[:, 1:], dH[:, :, 1:]
    C3, C4 = dpsi - Phi, dPhi - np.swapaxes(dPhi, 1, 2)
    Ca = constraint(H, sp, Pi, Phi)
    E = lambda s, *a: e(s, *a, optimize=True)
    P3 = Phi[:, :, 1:]                                          # Phi_ija: second index spatial
    G2 = g2[:, None]
    F = (0.5 * E('nai,nbc,nibc->na', m, U, dPi) - E('nij,nija->na', g, dPi[:, :, 1:]) - E('nij,nb,nijba->na', g, t, dPhi)
         + 0.5 * E('na,nbc,nij,nijbc->na', td, U, g, dPhi) + E('na,nij,nij->na', td, g, dHs)
         + E('nai,nijb,njk,nkcd,nbd,nc->na', m, P3, g, Phi, U, t) - 0.5 * E('nai,nijb,njk,nkcd,ncd,nb->na', m, P3, g, Phi, U, t)
         - E('nai,nb,nib->na', m, t, dH) + E('nij,nicd,njba,nbc,nd->na', g, Phi, Phi, U, t)
         - 0.5 * E('na,nij,nkl,nikc,nljd,ncd->na', td, g, g, P3, P3, U)
         - 0.25 * E('na,nij,nicd,njbe,ncb,nde->na', td, g, Phi, Phi, U, U) + 0.25 * E('na,ncd,nbe,ncb,nde->na', td, Pi, Pi, U, U)
         - E('nij,ni,nja->na', g, Hs, Pi[:, 1:]) - E('nb,nij,nbi,nja->na', t, g, Pi[:, :, 1:], Pi[:, 1:])
         - 0.25 * E('nai,nicd,nc,nd,nbe,nbe->na', m, Phi, t, t, Pi, U) + 0.5 * E('na,ncd,nbe,nce,nd,nb->na', td, Pi, Pi, U, t, t)
         + E('nai,nicd,nbe,nc,nb,nde->na', m, Phi, Pi, t, t, U) - E('nij,niba,nb,nje,ne->na', g, Phi, t, Pi[:, 1:], t)
         - 0.5 * E('nij,nicd,nc,nd,nja->na', g, Phi, t, t, Pi[:, 1:]) - E('nij,ni,njba,nb->na', g, Hs, Phi, t)
         + E('nai,nicd,nb,nbc,nd->na', m, Phi, H, U, t)
         + G2 * (E('nid,nida->na', g, C3[:, :, 1:]) - 0.5 * E('nai,ncd,nicd->na', m, U, C3))
         + 0.5 * E('na,ncd,ncd,nb,nb->na', td, Pi, U, H, t) - E('na,nij,nijc,nd,ncd->na', td, g, P3, H, U)
         + 0.5 * E('na,nij,ni,njcd,ncd->na', td, g, Hs, Phi, U))
    C2 = (E('njk,njika->nia', g, dPhi[:, :, :, 1:]) - 0.5 * E('naj,ncd,njicd->nia', m, U, dPhi) + E('nb,niba->nia', t, dPi)
          - 0.5 * E('na,ncd,nicd->nia', td, U, dPi) + dH + 0.5 * E('naj,njcd,nief,nce,ndf->nia', m, Phi, Phi, U, U)
          + 0.5 * E('njk,njcd,nike,ncd,ne,na->nia', g, Phi, P3, U, t, td) - E('njk,nmp,njma,nikp->nia', g, g, P3, P3[:, :, :, 1:])
          + 0.5 * E('nicd,nbe,na,ncb,nde->nia', Phi, Pi, td, U, U) + 0.25 * E('nicd,nbe,na,nbe,nc,nd->nia', Phi, Pi, td, U, t, t)
          - E('nicd,nba,nc,nbd->nia', Phi, Pi, t, U) - 0.5 * E('nicd,nba,nc,nb,nd->nia', Phi, Pi, t, t, t)
          + 0.5 * G2[:, :, None] * (E('na,ncd,nicd->nia', td, U, C3) - 2 * E('nd,niad->nia', t, C3)))
    return Ca, F, C2, C3, C4


def linearise(f, *args):
    """Jacobians of f(*args) at every r: list of (n, out, in), by complex steps."""
    h, out = 1e-40, []
    for k, a in enumerate(args):
        cols = []
        for q in range(a.shape[1]):
            b = [x.astype(complex) for x in args]
            b[k][:, q] += 1j * h
            cols.append(np.imag(f(*b)) / h)
        out.append(np.stack(cols, 2))
    return out
