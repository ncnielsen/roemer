"""Reference points of the generalized harmonic system: d_t Q_ab from the covariant equation, with own geometry.

  R_ab - nabla_(a C_b) + g0 [ t_(a C_b) - 1/2 g_ab t^c C_c ] = 0,  C_a = H_a + Gamma_a,  Gamma_a = g^bc Gamma_abc
(Gundlach et al. 2005; Pretorius 2005; Lindblom et al. 2006, eqs 12-18), H_a = stored H_a + F_a with the damped-wave gauge
F_a = mu_L log(gamma^p/N) t_a - mu_S g_ai N^i / N (Lindblom & Szilagyi 2009, eq. A15), t_a = (-N, 0, 0, 0); the stored part is
carried with a constant velocity, d_t H_a = -v^k d_k H_a. The equation is linear in d_t d_t g_ab: its residual is evaluated for
zero and for the ten unit values, and the ten linear equations are solved. The solver's second-order form is used nowhere."""
from common import *

SEED = 20261227
POINTS = 48


def metric(rng, strong):
    N, s = rng.uniform(0.4, 1.6), 0.6 if strong else 0.1
    L = big(np.eye(3) + s * rng.uni(-0.5, 0.5, (3, 3)))
    gam = L @ L.T
    bu = big(s * rng.uni(-1, 1, (3,)))
    bl = gam @ bu
    g = zeros(4, 4)
    g[1:, 1:] = gam
    g[0, 1:] = g[1:, 0] = bl
    g[0, 0] = bl @ bu - mp.mpf(N) ** 2
    return big(g.astype(float))  # the doubles that are stored


def damped_wave(g, mu_l, mu_s, p):
    gam = g[1:, 1:]
    gi, det = inverse(gam)
    bl = g[0, 1:]
    bu = gi @ bl
    N = mp.sqrt(bl @ bu - g[0, 0])
    F = -(g[:, 1:] @ bu) * (mu_s / N)
    F[0] -= mu_l * (p * mp.log(det) - mp.log(N)) * N
    return F


def residual(par, g, dg, ddg, h, dh, fixed):
    g0 = par[0]
    F, dF = fixed
    gi, dgi, Gl, dGl, G, dG = geometry(g, dg, ddg)
    ric = es("abad->bd", riemann(G, dG))
    tr = es("bc,abc->a", gi, Gl)
    dtr = es("ebc,abc->ea", dgi, Gl) + es("bc,eabc->ea", gi, dGl)
    C = h + F + tr
    nC = dh + dF + dtr - es("cab,c->ab", G, C)
    N = 1 / mp.sqrt(-gi[0, 0])
    td = zeros(4)
    td[0] = -N
    tC = (gi @ td) @ C
    E = ric - (nC + nC.T) / 2 + g0 * ((outer(td, C) + outer(C, td)) / 2 - g * tC / 2)
    return np.array([E[a, b] for a, b in PAIRS], dtype=object), C, h + F


def solve(rows, rhs):
    inv, _ = inverse(rows)
    return inv @ rhs


def main():
    rng = Random(SEED)
    out = File("harmonic.txt", SEED, """Right-hand side of the generalized harmonic system at random points with C_a not zero.
Pairs (a, b) in the order tt tx ty tz xx xy xz yy yz zz. u: g_ab (10), Q_ab = d_t g_ab (10), stored H_a (4); d1: d_x, d_y, d_z of the 24
fields; d2: d_xx, d_xy, d_xz, d_yy, d_yz, d_zz of g_ab; rates: d_t of the 24 fields; constraint: C_a; source: H_a with the damped-wave part.""")
    for n in range(POINTS):
        g = metric(rng, n % 2 == 0)
        q, dgs, ddgs, dq = (big(rng.nor(s, sh)) for s, sh in ((0.5, (10,)), (0.5, (3, 10)), (0.7, (6, 10)), (0.7, (3, 10))))
        h, dh = big(rng.nor(0.5, (4,))), big(rng.nor(0.5, (3, 4)))
        damped, wave = n >= 8, n >= 16
        par = dict(gamma0=rng.uniform(0.2, 3) if damped else 0.0, mu_l=rng.uniform(-2, 2) if wave else 0.0, mu_s=rng.uniform(-2, 2) if wave else 0.0, exponent=rng.uniform(0.1, 1) if wave else 0.5)
        v = [rng.gauss(0, 0.4) if damped else 0.0 for _ in R3]
        p = [mp.mpf(x) for x in par.values()]
        dg = np.concatenate([full4(q)[None], full4(dgs)])
        ddg = zeros(4, 4, 4, 4)
        for i in R3:
            ddg[0, i + 1] = ddg[i + 1, 0] = full4(dq[i])
        for k, (i, j) in enumerate(S6):
            ddg[i + 1, j + 1] = ddg[j + 1, i + 1] = full4(ddgs[k])
        dH = zeros(4, 4)
        dH[1:] = dh
        dH[0] = -(big(v) @ dh)
        # the derivatives of F_a by a step into the complex plane (error 1e-60)
        e = mp.mpf(10) ** -30
        F = damped_wave(g, *p[1:])
        dF = np.array([[x.imag / e for x in damped_wave(g + mp.mpc(0, e) * dg[c], *p[1:])] for c in R4], dtype=object)
        base, C, H = residual(p, g, dg, ddg, h, dH, (F, dF))
        M = zeros(10, 10)
        for k, (a, b) in enumerate(PAIRS):
            one = ddg.copy()
            one[0, 0, a, b] = one[0, 0, b, a] = mp.mpf(1)
            M[:, k] = residual(p, g, dg, one, h, dH, (F, dF))[0] - base
        x = solve(M, -base)
        for k, (a, b) in enumerate(PAIRS):
            ddg[0, 0, a, b] = ddg[0, 0, b, a] = x[k]
        end, _, _ = residual(p, g, dg, ddg, h, dH, (F, dF))
        assert max(abs(r) for r in end) < mp.mpf(10) ** -40, "not linear in the second time derivative"
        gv = [g[a, b] for a, b in PAIRS]
        out.point("point", **par, vx=v[0], vy=v[1], vz=v[2])
        out.put("u", gv + list(q) + list(h))
        out.put("d1", np.concatenate([dgs, dq, dh], axis=1))
        out.put("d2", ddgs)
        out.put("rates", list(q) + list(x) + list(dH[0]))
        # C_a and H_a do not contain d_t d_t g
        out.put("constraint", C)
        out.put("source", H)
    out.close()


if __name__ == "__main__":
    main()
