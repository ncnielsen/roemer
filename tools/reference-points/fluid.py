"""Reference points of the relativistic fluid (Valencia form), without and with a magnetic field, from the four-dimensional tensors only.

  T^mn = (rho h + b^2) u^m u^n + (p + b^2/2) g^mn - b^m b^n,  *F^mn = b^m u^n - b^n u^m,  Gamma-law gas,
  b^m = [B^m + (B.u) u^m]/W, from B^m = -*F^mn n_n and b.u = 0.
Conserved: sqrt(g) (D, S_j, tau) = sqrt(-g) (rho u^0, T^0_j, -T^0n n_n - rho u^0); fluxes the same with an upper index a in the place of 0.
Sources: sqrt(-g) T^mn d_j g_mn / 2 for S_j and -sqrt(-g) T^mn nabla_m n_n for the energy, with d_t g_ij from K_ij. (The time derivatives
of lapse and shift must cancel; arbitrary values are put in.) Speeds: the outermost eigenvalues of (dU/dw)^-1 dF/dw.
Stress-energy: E = T_mn n^m n^n, S_i = -T_in n^n, S_ij = T_ij, S.
Magnetised, with the vector potential A_i and the scalar Phi~ = sqrt(g) Phi linear in the coordinates and everything else constant:
  E_c = sqrt(-g) *F^ab (a, b, c cyclic),  d_t A_c = -E_c - d_c(alpha Phi - b^j A_j),
  d_t Phi~ = -d_j(alpha sqrt(g) g^jm A_m - b^j Phi~) - xi alpha Phi~  (Etienne et al. 2015)."""
from common import *

SEED = 20261229
POINTS = 60
EDGES = 30


def lower4(g, al, be):
    bl = g @ be
    G = zeros(4, 4)
    G[0, 0] = be @ bl - al**2
    G[0, 1:] = G[1:, 0] = bl
    G[1:, 1:] = g
    return G


def tensors(gamma, G, GI, al, be, w, B):
    rho, v, p = w[0], w[1:4], w[4]
    W = 1 / mp.sqrt(1 - v @ G[1:, 1:] @ v)
    u = np.array([W / al] + [W * (v[i] - be[i] / al) for i in R3], dtype=object)
    Bm = np.array([mp.mpf(0)] + list(B), dtype=object)
    ul = G @ u
    b = (Bm + (Bm @ ul) * u) / W
    b2 = b @ G @ b
    h = 1 + gamma / (gamma - 1) * p / rho
    return rho * u, (rho * h + b2) * outer(u, u) + (p + b2 / 2) * GI - outer(b, b), outer(b, u) - outer(u, b)


def densities(gamma, G, GI, al, be, sq, w, B):
    N, T, F = tensors(gamma, G, GI, al, be, w, B)
    mixed, J = T @ G, al * T[:, 0]
    row = lambda m: [sq * N[m]] + [sq * mixed[m, 1 + j] for j in R3] + [sq * (J[m] - N[m])]
    return row(0), [row(1 + a) for a in R3], sq * F, T


def speeds(gamma, G, GI, al, be, sq, w, B, a, magnetised):
    """Smallest and largest eigenvalue along axis a (B^a fixed), derivatives by a step into the complex plane."""
    other = [i for i in R3 if i != a] if magnetised else []
    n = 5 + len(other)
    x0 = list(w) + [B[i] for i in other]
    e = mp.mpf(10) ** -30
    J0, J1 = zeros(n, n), zeros(n, n)
    for k in range(n):
        x = list(x0)
        size = abs(x0[k]) if k in (0, 4) else mp.mpf(1) if k < 4 else max(abs(b) for b in B)
        x[k] = x[k] + mp.mpc(0, e * size)
        Bc = list(B)
        for i, q in zip(other, x[5:]):
            Bc[i] = q
        U, F, D, _ = densities(gamma, G, GI, al, be, sq, np.array(x[:5], dtype=object), Bc)
        im = lambda c: mp.mpc(c).imag / e
        J0[:, k] = [im(c) for c in U] + [im(D[1 + i, 0]) for i in other]
        J1[:, k] = [im(c) for c in F[a]] + [im(D[1 + i, 1 + a]) for i in other]
    inv, _ = inverse(J0)
    ev = mp.eig(mp.matrix((inv @ J1).tolist()), left=False, right=False)
    assert max(abs(mp.im(x)) for x in ev) < mp.mpf(10) ** -10
    ev = sorted(mp.re(x) for x in ev)
    return [ev[0], ev[-1]]


def random_point(rng, magnetised, still):
    c = {}
    Q, _ = np.linalg.qr(rng.nor(1, (3, 3)))
    g = Q @ np.diag(10 ** rng.uni(-0.5, 1.0, (3,))) @ Q.T
    c["g"] = np.array([g[i, j] for i, j in S6])
    c["K"], c["alpha"], c["beta"] = rng.nor(0.5, (6,)), rng.uni(0.1, 1.3, (1,)), rng.nor(0.4, (3,))
    c["dalpha"], c["dbeta"], c["dg"] = rng.nor(1, (3,)), rng.nor(1, (3, 3)), rng.nor(1, (3, 6))
    v, W = rng.nor(1, (3,)), 10 ** rng.uniform(0.02, 1)
    v = v / np.sqrt(v @ g @ v) * (0.0 if still else np.sqrt(1 - 1 / W**2))
    rho = 10 ** rng.uniform(-6, 0)
    p = rho * 10 ** rng.uniform(-4, 1)
    c["w"] = np.array([rho, *v, p])
    sg = np.sqrt(np.linalg.det(g))
    if magnetised:
        # b^2/rho between 1e-3 and 30
        e = rng.nor(1, (3,))
        e /= np.sqrt(e @ g @ e)
        Bt = e * sg * np.sqrt(10 ** rng.uniform(-3, 1.5) * rho / (1 - v @ g @ v + (e @ g @ v) ** 2))
        size = np.abs(Bt).max()
        s = size * rng.uni(-1, 1, (3,))
        lin = np.diag(size * rng.uni(-1, 1, (3,)))  # lin[i][j] = d_j A_i, with curl Bt
        for i in range(3):
            j, k = (i + 1) % 3, (i + 2) % 3
            lin[k, j], lin[j, k] = Bt[i] / 2 + s[i], -Bt[i] / 2 + s[i]
        c["potential"] = np.concatenate([size * rng.uni(-1, 1, (3,)), lin.ravel(), size * rng.uni(-1, 1, (4,)), rng.uni(0, 2, (1,))])
    return c


def answers(out, gamma, c, magnetised):
    gm, k = mp.mpf(gamma), {n: big(x) for n, x in c.items()}
    g, K, al, be, da, db, w = full3(k["g"]), full3(k["K"]), k["alpha"][0], k["beta"], k["dalpha"], k["dbeta"], k["w"]
    dg = np.array([full3(x) for x in k["dg"]])
    G = lower4(g, al, be)
    GI, _ = inverse(G)
    gi, det = inverse(g)
    sg = mp.sqrt(det)
    sq = al * sg
    B = [mp.mpf(0)] * 3
    if magnetised:
        A0, lin, P0, P1, xi = k["potential"][:3], k["potential"][3:12].reshape(3, 3), k["potential"][12], k["potential"][13:16], k["potential"][16]
        B = [(lin[(i + 2) % 3, (i + 1) % 3] - lin[(i + 1) % 3, (i + 2) % 3]) / sg for i in R3]
    U, F, D, T = densities(gm, G, GI, al, be, sq, w, B)
    # the derivatives of the 4-metric
    dG = zeros(4, 4, 4)

    def derivative(dgk, dbk, dak):
        M = zeros(4, 4)
        M[0, 1:] = M[1:, 0] = dgk @ be + g @ dbk
        M[1:, 1:] = dgk
        M[0, 0] = be @ dgk @ be + 2 * (be @ g @ dbk) - 2 * al * dak
        return M

    for i in R3:
        dG[1 + i] = derivative(dg[i], db[i], da[i])
    low = db @ g  # low[i, j] = g_kj d_i b^k
    gdot = -2 * al * K + es("k,kij->ij", be, dg) + low + low.T
    dal_t = mp.mpf(9) / 10
    dG[0] = derivative(gdot, big(np.array([0.3, -0.7, 0.2])), dal_t)
    momentum = [sq / 2 * (T * dG[1 + j]).sum() for j in R3]
    dal = [dal_t] + list(da)
    energy = mp.mpf(0)
    for m in R4:
        for n in R4:
            G0 = sum(GI[0, l] * (dG[m][l, n] + dG[n][m, l] - dG[l][m, n]) for l in R4) / 2
            energy -= sq * T[m, n] * ((-dal[m] if n == 0 else 0) + G0 * al)
    Tl = G @ T @ G
    nu = np.array([1 / al] + [-b / al for b in be], dtype=object)
    flow = -(Tl @ nu)[1:]
    out.point("magnetised" if magnetised else "fluid", gamma=gamma)
    out.put("metric", np.concatenate([np.ravel(c[n]) for n in ("g", "K", "alpha", "beta", "dalpha", "dbeta", "dg")]))
    out.put("primitives", w)
    if magnetised:
        out.put("field", B)
    out.put("conserved", U)
    out.put("fluxes", F)
    out.put("speeds", [speeds(gm, G, GI, al, be, sq, w, B, a, magnetised) for a in R3])
    out.put("sources", [mp.mpf(0)] + momentum + [energy])
    out.put("stress", [nu @ Tl @ nu] + list(flow) + [Tl[1 + i, 1 + j] for i, j in S6] + [(gi * Tl[1:, 1:]).sum()])
    if magnetised:
        out.put("potential", k["potential"])
        E = [D[1 + (i + 1) % 3, 1 + (i + 2) % 3] for i in R3]
        rate = [-E[i] - (al * P1[i] / sg - be @ lin[:, i]) for i in R3]
        out.put("potential_rates", rate + [be @ P1 - al * sg * (gi * lin.T).sum() - xi * al * P0])


def fast_cone(gamma, G, GI, al, be, sq, w, B, a):
    """The speeds along a that the solver uses (Gammie et al. 2003): the fast speed c with c^2 = vA^2 + cs^2 (1 - vA^2) taken as the same in
    every direction of the fluid's frame. A front k = (-l, e_a) then has (u.k)^2 (1 - c^2) = c^2 k.k."""
    rho, p = w[0], w[4]
    N, T, F = tensors(gamma, G, GI, al, be, w, B)
    u = N / rho
    rhoh = rho + gamma / (gamma - 1) * p
    b2 = 2 * ((T @ G @ u) @ G @ u - rhoh + p)  # T_mn u^m u^n = rho h - p + b^2/2
    va2 = b2 / (rhoh + b2)
    c2 = va2 + gamma * p / rhoh * (1 - va2)
    A = u[0] ** 2 * (1 - c2) - c2 * GI[0, 0]
    H = -u[0] * u[1 + a] * (1 - c2) + c2 * GI[0, 1 + a]
    C = u[1 + a] ** 2 * (1 - c2) - c2 * GI[1 + a, 1 + a]
    root = mp.sqrt(H * H - A * C)
    return (-H - root) / A, (-H + root) / A


def edge(out, rng, axis, gamma):
    """Four states that meet at an edge along `axis`, in the quadrants (X, Y) = (left or right along a, along b), a and b the next two axes
    in cyclic order. A_axis = f(x_a) + g(x_b) with a kink at the edge, A_b = s x_a. The electric field there is that of two HLL fluxes, one along
    each direction (Londrillo & Del Zanna 2004): F = (c+ F_L + c- F_R - c+ c- (U_R - U_L)) / (c+ + c-) for U = sqrt(g) B, the speeds the
    largest of the two faces that meet at the edge."""
    a, b = (axis + 1) % 3, (axis + 2) % 3
    c = random_point(rng, False, False)
    g, al, be = full3(big(c["g"])), big(c["alpha"])[0], big(0.5 * c["beta"])
    G = lower4(g, al, be)
    GI, _ = inverse(G)
    sg = mp.sqrt(inverse(g)[1])
    gf = np.array(g.astype(float))
    states = []
    for _ in range(4):
        v, W = rng.nor(1, (3,)), rng.uniform(1.01, 1.4)
        v = v / np.sqrt(v @ gf @ v) * np.sqrt(1 - 1 / W**2)
        rho = rng.uniform(0.5, 1.5)
        states.append(np.array([rho, *v, rho * rng.uniform(0.1, 1)]))
    size = float(sg) / np.sqrt(np.trace(gf))
    fl, fr, gl, gr, s = (size * rng.uni(-1, 1, (5,))).tolist()
    E, lam = {}, {}
    B = {}
    for X in (0, 1):
        for Y in (0, 1):
            w = big(states[2 * X + Y])
            Bt = [mp.mpf(0)] * 3
            Bt[a], Bt[b], Bt[axis] = mp.mpf((gl, gr)[Y]), -mp.mpf((fl, fr)[X]), mp.mpf(s)
            B[X, Y] = [x / sg for x in Bt]
            _, _, D = tensors(gamma, G, GI, al, be, w, B[X, Y])
            E[X, Y] = al * sg * D[1 + a, 1 + b]
            lam[X, Y] = {n: fast_cone(gamma, G, GI, al, be, al * sg, w, B[X, Y], n) for n in (a, b)}
    ap = max([mp.mpf(0)] + [lam[q][a][1] for q in lam])
    am = -min([mp.mpf(0)] + [lam[q][a][0] for q in lam])
    bp = max([mp.mpf(0)] + [lam[q][b][1] for q in lam])
    bm = -min([mp.mpf(0)] + [lam[q][b][0] for q in lam])
    wa, wb = (ap / (ap + am), am / (ap + am)), (bp / (bp + bm), bm / (bp + bm))
    e = sum(wa[X] * wb[Y] * E[X, Y] for X, Y in E)
    # the field's own jumps: -E is the flux of B^b along a, E that of B^a along b
    e += ap * am / (ap + am) * (mp.mpf(fl) - mp.mpf(fr)) - bp * bm / (bp + bm) * (mp.mpf(gr) - mp.mpf(gl))
    out.point("edge", gamma=gamma, axis=str(axis))
    out.put("metric", list(c["g"]) + [0.0] * 6 + list(c["alpha"]) + list(0.5 * c["beta"]) + [0.0] * 30)
    out.put("states", np.concatenate(states))
    out.put("slopes", [fl, fr, gl, gr, s])
    out.put("fields", np.concatenate([B[X, Y] for X in (0, 1) for Y in (0, 1)]))
    out.put("rate", [-e])


def main():
    law = lambda rng: [4 / 3, 5 / 3, 2.0, rng.uniform(1.3, 2)][rng.randrange(4)]
    fields = """metric: g_ij (6), K_ij (6), lapse, shift (3), d_i lapse (3), d_i shift^k (i outer, 9), d_i g_kl (i outer, 18); primitives: rho, v^i, p;"""
    answer = """conserved: sqrt(g) (D, S_i, tau); fluxes: along x, y, z; speeds: smallest and largest along x, y, z; sources; stress: E, S_i, S_ij (6), S."""
    rng = Random(SEED)
    out = File("fluid.txt", SEED, "The relativistic fluid at random points.\n" + fields + "\n" + answer)
    for n in range(POINTS):
        answers(out, law(rng), random_point(rng, False, n % 10 == 0), False)
    out.close()
    rng = Random(SEED + 1)
    out = File("magnetised.txt", SEED + 1, "The magnetised relativistic fluid at random points.\n" + fields + "\n" + answer + """
field: B^i; potential: A_i at the origin (3), d_j A_i (i outer, 9), Phi~ at the origin, d_j Phi~ (3), xi; potential_rates: d_t A_i (3) for the same
fluid, field and metric everywhere, d_t Phi~ at the origin (elsewhere - xi lapse d_j Phi~ x^j more).""")
    for n in range(POINTS):
        answers(out, law(rng), random_point(rng, True, n % 10 == 0), True)
    out.close()
    rng = Random(SEED + 2)
    out = File("edges.txt", SEED + 2, """The electric field where four states of a magnetised fluid meet at an edge along `axis`; a, b the next axes in cyclic order.
metric: as in fluid.txt, constant; states: rho, v^i, p of the quadrants (left, left), (left, right), (right, left), (right, right) along (a, b);
slopes: d_a A_axis left and right, d_b A_axis left and right, d_a A_b; fields: B^i of the quadrants; rate: d_t A_axis at the edge.""")
    for n in range(EDGES):
        edge(out, rng, n % 3, law(rng))
    out.close()


if __name__ == "__main__":
    main()
