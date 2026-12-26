"""Reference points of scalar Gauss-Bonnet gravity in the modified generalized harmonic formulation: the second time derivatives of
metric and scalar from the covariant field equations, with own geometry.

Action: integral of sqrt(-g) [R/2 - (d phi)^2/2 + beta(phi) GB]. With B_ab = beta' nabla_a nabla_b phi + beta'' d_a phi d_b phi, the double
dual P_abcd of the Riemann tensor and Q_ab = 8 P_acbd B^cd, the trace-reversed equations are
  R_ab - d_a phi d_b phi + (Q_ab - g_ab Q/2) - (X_ab - g_ab X/2) - kappa/2 [n_a C_b + n_b C_a - (1 + rho) n^c C_c g_ab] = 0,
  box phi + beta' GB = 0,
  X_ab = hat-g_(a^d nabla_|d| C_b) - hat-g_ab nabla^c C_c / 2,  C_c = H_c + tilde-g^ab Gamma_cab,
  tilde-g^ab = g^ab - a~ n^a n^b,  hat-g^ab = g^ab - a^ n^a n^b  (Kovacs & Reall 2020; East & Ripley 2021).
Factor and sign of Q_ab follow from the Bianchi identity: nabla^a (P_acbd nabla^c nabla^d beta) = -GB d_b beta / 8, which
`python3 gauss_bonnet.py --identity` checks on a metric that is no solution. The equations are linear in the eleven second time derivatives:
the residual is evaluated for zero and the eleven unit values, and the linear equations are solved."""
import sys
from common import *

SEED = 20261228
POINTS = 40


def double_dual(g, Rd, ric, Rs):
    gr, gg = outer(g, ric), outer(g, g)
    t = lambda m, order: np.transpose(m, order)
    # g_ac R_bd - g_ad R_bc - g_bc R_ad + g_bd R_ac, from outer products with the factors' indices (0 1) and (2 3)
    W = t(gr, (0, 2, 1, 3)) - t(gr, (0, 2, 3, 1)) - t(gr, (2, 0, 1, 3)) + t(gr, (2, 0, 3, 1))
    return Rd - W + (t(gg, (0, 2, 1, 3)) - t(gg, (0, 2, 3, 1))) * (Rs / 2)


def curvature(g, dg, ddg):
    gi, dgi, Gl, dGl, G, dG = geometry(g, dg, ddg)
    R = riemann(G, dG)
    Rd = es("ae,ebcd->abcd", g, R)
    ric = es("abad->bd", R)
    Rs = (gi * ric).sum()
    up = es("ae,ebcd->abcd", gi, Rd)
    up = es("bf,afcd->abcd", gi, up)
    up = es("cg,abgd->abcd", gi, up)
    up = es("dh,abch->abcd", gi, up)
    GB = (Rd * up).sum() - 4 * (ric * (gi @ ric @ gi)).sum() + Rs**2
    return gi, dgi, Gl, dGl, G, Rd, ric, Rs, GB


def residual(par, g, dg, ddg, dph, ddph, h, dh):
    at, ah, kappa, rho, b1, b2 = par
    gi, dgi, Gl, dGl, G, Rd, ric, Rs, GB = curvature(g, dg, ddg)
    hess = ddph - es("eab,e->ab", G, dph)
    B = b1 * hess + b2 * outer(dph, dph)
    Q = 8 * es("acbd,cd->ab", double_dual(g, Rd, ric, Rs), gi @ B @ gi)
    reverse = lambda m: m - g * ((gi * m).sum() / 2)
    N = 1 / mp.sqrt(-gi[0, 0])
    nd = zeros(4)
    nd[0] = -N
    nu = gi @ nd
    dN = dgi[:, 0, 0] * (N**3 / 2)
    dnu = -(outer(dN, gi[:, 0]) + N * dgi[:, :, 0])  # n^a = -N g^a0
    gt = gi - at * outer(nu, nu)
    dgt = dgi - at * (es("ca,b->cab", dnu, nu) + es("a,cb->cab", nu, dnu))
    gh = gi - ah * outer(nu, nu)
    C = h + es("ab,cab->c", gt, Gl)
    dC = dh + es("eab,cab->ec", dgt, Gl) + es("ab,ecab->ec", gt, dGl)
    nC = dC - es("edc,e->dc", G, C)
    X = (g @ gh) @ nC
    X = (X + X.T) / 2 - (g @ gh @ g) * ((gi * nC).sum() / 2)
    damp = (outer(nd, C) + outer(C, nd) - (1 + rho) * (nu @ C) * g) * (kappa / 2)
    E = ric - outer(dph, dph) + reverse(Q) - reverse(X) - damp
    S = (gi * hess).sum() + b1 * GB
    return np.array([E[a, b] for a, b in PAIRS] + [S], dtype=object), C


def identity():
    """nabla^a (P_acbd nabla^c nabla^d beta) / (GB d_b beta) = -1/8 on a random analytic metric, by differences in 50 digits."""
    rng = Random(5)
    amp, wave, phase = big(rng.uni(-0.08, 0.08, (4, 4, 3))), big(rng.uni(-1.2, 1.2, (4, 4, 3, 4))), big(rng.uni(-3, 3, (4, 4, 3)))
    pa, pk, pp = big(rng.uni(-0.4, 0.4, (3,))), big(rng.uni(-1, 1, (3, 4))), big(rng.uni(-3, 3, (3,)))
    diff = lambda s, order: [mp.sin(s), mp.cos(s), -mp.sin(s)][order]

    def jet(x):
        g, dg, dd = zeros(4, 4), zeros(4, 4, 4), zeros(4, 4, 4, 4)
        for a in R4:
            g[a, a] += -1 if a == 0 else 1
        dph, ddph = zeros(4), zeros(4, 4)
        for a in R4:
            for b in range(a, 4):
                for k in R3:
                    s, w = wave[a, b, k] @ x + phase[a, b, k], wave[a, b, k]
                    for i, j in {(a, b), (b, a)}:
                        g[i, j] += amp[a, b, k] * diff(s, 0)
                        dg[:, i, j] += amp[a, b, k] * diff(s, 1) * w
                        dd[:, :, i, j] += amp[a, b, k] * diff(s, 2) * outer(w, w)
        for k in R3:
            s = pk[k] @ x + pp[k]
            dph += pa[k] * diff(s, 1) * pk[k]
            ddph += pa[k] * diff(s, 2) * outer(pk[k], pk[k])
        return g, dg, dd, dph, ddph

    def tensor(x):
        g, dg, dd, dph, ddph = jet(x)
        gi, _, _, _, G, Rd, ric, Rs, GB = curvature(g, dg, dd)
        B = ddph - es("eab,e->ab", G, dph)
        return es("acbd,cd->ab", double_dual(g, Rd, ric, Rs), gi @ B @ gi), gi, G, GB, dph

    x, e = big(np.array([0.3, -0.2, 0.5, 0.1])), mp.mpf(10) ** -15
    T, gi, G, GB, dph = tensor(x)
    unit = lambda c: np.array([e if i == c else mp.mpf(0) for i in R4], dtype=object)
    dT = np.array([(tensor(x + unit(c))[0] - tensor(x - unit(c))[0]) / (2 * e) for c in R4])
    nT = dT - es("eca,eb->cab", G, T) - es("ecb,ae->cab", G, T)
    div = es("ca,cab->b", gi, nT)
    print("nabla^a(P_acbd nabla^c nabla^d beta) / (GB d_b beta), to be -1/8:", [mp.nstr(div[b] / (GB * dph[b]), 15) for b in R4])


def main():
    rng = Random(SEED)
    out = File("gauss_bonnet.txt", SEED, """Second time derivatives of metric and scalar in scalar Gauss-Bonnet gravity at random points with C_a not zero.
Pairs (a, b) in the order tt tx ty tz xx xy xz yy yz zz. u: g_ab (10), phi, Q_ab = d_t g_ab (10), d_t phi, H_a (4), the coupling's weight
(b1 = lambda times it); d1: d_x, d_y, d_z of the 27 fields; d2: d_xx, d_xy, d_xz, d_yy, d_yz, d_zz of g_ab and phi; b2: beta''; rates: d_t of the 27
fields; constraint: C_a.""")
    from harmonic import metric
    for n in range(POINTS):
        g = metric(rng, n % 2 == 1)
        gauge, coupled = n >= 8, n < 8 or n >= 16
        par = dict(a_tilde=rng.uniform(0, 0.5) if gauge else 0.0, a_hat=rng.uniform(0, 0.8) if gauge else 0.0, kappa=rng.uniform(-2, 0) if gauge else 0.0, rho=rng.uniform(-0.5, 0.5) if gauge else 0.0)
        lam, weight = rng.uniform(-0.05, 0.05) if coupled else 0.0, rng.uniform(0.5, 1)
        b2 = rng.uniform(-0.1, 0.1) if n >= 32 else 0.0  # the solver's runs have beta'' = 0; its point function has not
        v = [rng.gauss(0, 0.4) if gauge else 0.0 for _ in R3]
        gv = np.array([g[a, b] for a, b in PAIRS], dtype=object)
        phi, dphi = mp.mpf(rng.gauss(0, 0.4)), big(rng.nor(0.4, (4,)))
        q, dgs, dq, ddgs = big(rng.nor(0.3, (10,))), big(rng.nor(0.3, (3, 10))), big(rng.nor(0.4, (3, 10))), big(rng.nor(0.4, (6, 10)))
        dpt, ddphs, h, dh = big(rng.nor(0.5, (3,))), big(rng.nor(0.5, (6,))), big(rng.nor(0.4, (4,))), big(rng.nor(0.4, (3, 4)))
        dg = np.concatenate([full4(q)[None], full4(dgs)])
        ddg, ddph, dH = zeros(4, 4, 4, 4), zeros(4, 4), zeros(4, 4)
        for i in R3:
            ddg[0, i + 1] = ddg[i + 1, 0] = full4(dq[i])
            ddph[0, i + 1] = ddph[i + 1, 0] = dpt[i]
        for k, (i, j) in enumerate(S6):
            ddg[i + 1, j + 1] = ddg[j + 1, i + 1] = full4(ddgs[k])
            ddph[i + 1, j + 1] = ddph[j + 1, i + 1] = ddphs[k]
        dH[1:] = dh
        dH[0] = -(big(v) @ dh)
        p = [mp.mpf(x) for x in par.values()] + [mp.mpf(lam) * mp.mpf(weight), mp.mpf(b2)]

        def at(x):
            dd, dp = ddg.copy(), ddph.copy()
            for k, (a, b) in enumerate(PAIRS):
                dd[0, 0, a, b] = dd[0, 0, b, a] = x[k]
            dp[0, 0] = x[10]
            return residual(p, g, dg, dd, dphi, dp, h, dH)

        base, C = at(zeros(11))
        M = zeros(11, 11)
        for k in range(11):
            one = zeros(11)
            one[k] = mp.mpf(1)
            M[:, k] = at(one)[0] - base
        inv, _ = inverse(M)
        x = inv @ -base
        assert max(abs(r) for r in at(x)[0]) < mp.mpf(10) ** -38, "not linear in the second time derivatives"
        out.point("point", **par, **{"lambda": lam}, b2=b2, vx=v[0], vy=v[1], vz=v[2])
        out.put("u", list(gv) + [phi] + list(q) + [dphi[0]] + list(h) + [weight])
        out.put("d1", [list(dgs[i]) + [dphi[1 + i]] + list(dq[i]) + [dpt[i]] + list(dh[i]) + [0.0] for i in R3])
        out.put("d2", [list(ddgs[k]) + [ddphs[k]] for k in range(6)])
        out.put("rates", list(q) + [dphi[0]] + list(x) + list(dH[0]) + [0.0])
        out.put("constraint", C)
    out.close()


if __name__ == "__main__":
    identity() if "--identity" in sys.argv else main()
