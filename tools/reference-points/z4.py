"""Reference points of Z4c, CCZ4, Z4cc and BSSN: the right-hand sides from the physical (tensor) form of the equations, with exact
derivatives of random polynomials.

ADM:  d_t g_ij = -2 a K_ij + L_b g_ij
Z4 (Bona et al. 2003; Alic et al. 2012, eqs 2-5; CCZ4, and Z4cc, which is the same system):
  d_t K_ij = -D_iD_j a + a[R_ij + D_iZ_j + D_jZ_i - 2K_il K^l_j + (K - 2T)K_ij - k1(1+k2) T g_ij]
             - 8 pi a [S_ij - (S - rho) g_ij/2] + L_b K_ij
  d_t T    = a/2 [R + 2 D_jZ^j + (K - 2T)K - K_ijK^ij - 2 Z^j d_ja/a - 2 k1(2+k2) T - 16 pi rho] + b.d T
  d_t Z_i  = a [D_j(K_i^j - d_i^j K) + d_iT - 2K_i^jZ_j - T d_ia/a - k1 Z_i - 8 pi S_i] + L_b Z_i
Z4c (Bernuzzi & Hilditch 2010; Hilditch et al. 2013, eqs 1-4), with hatD_iZ_j = gt_kj d_i Zt^k, Zt^i = gt^ij Z_j:
  d_t K_ij = -D_iD_j a + a[R_ij - 2K_ikK^k_j + K K_ij + 2 hatD_(iZ_j) - k1(1+k2) T g_ij] + 4 pi a[g_ij(S-rho) - 2S_ij] + L_b K_ij
  d_t T    = a[(R - K_ijK^ij + K^2)/2 - 8 pi rho + hatD_iZ^i - k1(2+k2) T] + b.d T
  d_t Zt^i = a gt^ij [M_j + d_jT - 2 k1 Z_j] + b.d Zt^i
  (the 2 before k1 is that of the published conformal equation, -2 a k1 (G^i - G_d^i); from the Z_i equation it would be 1.)
  With the evolved G^i in the undifferentiated term of the conformal Ricci tensor (Roemer's default) R_ij has the terms
  Zt^k (Gt_ijk + Gt_jik) more.
BSSN: ADM with a times the Hamiltonian constraint subtracted from the trace of d_t K_ij, 2 a gt^ij M_j added to d_t G^i, and the evolved
  G^i in the differentiated term of the conformal Ricci tensor (Bruegmann et al. 2008).
Everything is then changed to chi, gt_ij, Khat, At_ij, T, G^i by the chain rule: the conformal equations are used nowhere."""
from common import *
from jets import Jet, Space, random_polynomial

SEED = 20261226
STATES = 12
SP = Space(2)
PI = mp.pi


def total(it):
    out = None
    for t in it:
        out = t if out is None else out + t
    return out


def sym(c):
    m = [[None] * 3 for _ in R3]
    for v, (i, j) in zip(c, S6):
        m[i][j] = m[j][i] = v
    return m


def inv3(g):
    d = g[0][0] * (g[1][1] * g[2][2] - g[1][2] * g[1][2]) - g[0][1] * (g[0][1] * g[2][2] - g[1][2] * g[0][2]) + g[0][2] * (g[0][1] * g[1][2] - g[1][1] * g[0][2])
    r = d.pow(-1)
    c = [[None] * 3 for _ in R3]
    for i in R3:
        for j in R3:
            a, b = [k for k in R3 if k != j], [k for k in R3 if k != i]
            minor = g[a[0]][b[0]] * g[a[1]][b[1]] - g[a[0]][b[1]] * g[a[1]][b[0]]
            c[i][j] = (minor if (i + j) % 2 == 0 else -minor) * r
    return c, d


def christoffel(g, gi):
    return [[[total(gi[k][l] * (g[l][j].D(i) + g[l][i].D(j) - g[i][j].D(l)) for l in R3) * mp.mpf(0.5) for j in R3] for i in R3] for k in R3]


def ricci(C):
    return [[total(C[k][i][j].D(k) - C[k][i][k].D(j) for k in R3) + total(C[k][k][l] * C[l][i][j] - C[k][j][l] * C[l][i][k] for k in R3 for l in R3) for j in R3] for i in R3]


class Geo:
    pass


def fields(rng, theta):
    """Random smooth physical fields, off the constraint surface: g_ij, K_ij, T, Z_i, lapse, shift, and rho, S_i, S_ij."""
    P = lambda c0, amp: random_polynomial(SP, rng, c0, amp)
    f = {}
    f["g"] = sym([P(1.3 if i == j else 0.0, 0.25) for i, j in S6])
    f["K"] = sym([P(0.0, 0.4) for _ in S6])
    f["T"] = P(0.0, 0.3)
    f["Z"] = [P(0.0, 0.3) for _ in R3]
    f["a"] = P(0.8, 0.25)
    f["b"] = [P(0.0, 0.3) for _ in R3]
    f["rho"] = P(0.0, 0.05)
    f["Si"] = [P(0.0, 0.05) for _ in R3]
    f["Sij"] = sym([P(0.0, 0.05) for _ in S6])
    if not theta:
        f["T"] = Jet.const(SP, 0)
    return f


def geometry3(f):
    q = Geo()
    g, K, a, b = f["g"], f["K"], f["a"], f["b"]
    q.gi, q.det = inv3(g)
    q.C = christoffel(g, q.gi)
    q.R = ricci(q.C)
    q.Rs = total(q.gi[i][j] * q.R[i][j] for i in R3 for j in R3)
    q.trK = total(q.gi[i][j] * K[i][j] for i in R3 for j in R3)
    q.Kmix = [[total(q.gi[i][k] * K[k][j] for k in R3) for j in R3] for i in R3]  # K^i_j
    q.Kup = [[total(q.Kmix[i][k] * q.gi[k][j] for k in R3) for j in R3] for i in R3]
    q.KK = total(q.Kup[i][j] * K[i][j] for i in R3 for j in R3)
    q.K2 = [[total(K[i][l] * q.Kmix[l][j] for l in R3) for j in R3] for i in R3]
    q.DDa = [[a.D(i).D(j) - total(q.C[k][i][j] * a.D(k) for k in R3) for j in R3] for i in R3]
    q.Lg = [[total(b[k] * g[i][j].D(k) + g[k][j] * b[k].D(i) + g[i][k] * b[k].D(j) for k in R3) for j in R3] for i in R3]
    q.LK = [[total(b[k] * K[i][j].D(k) + K[k][j] * b[k].D(i) + K[i][k] * b[k].D(j) for k in R3) for j in R3] for i in R3]
    # M_i = D_j (K^j_i - delta^j_i K)
    q.M = [total(q.Kmix[j][i].D(j) for j in R3) + total(q.C[j][j][l] * q.Kmix[l][i] - q.C[l][j][i] * q.Kmix[j][l] for j in R3 for l in R3) - q.trK.D(i) for i in R3]
    q.S = total(q.gi[i][j] * f["Sij"][i][j] for i in R3 for j in R3)
    q.H = q.Rs + q.trK * q.trK - q.KK - f["rho"] * (16 * PI)
    q.gdot = [[a * K[i][j] * -2 + q.Lg[i][j] for j in R3] for i in R3]
    # the conformal metric
    q.chi = q.det.pow(mp.mpf(-1) / 3)
    r = q.chi.pow(-1)
    q.gt = [[q.chi * g[i][j] for j in R3] for i in R3]
    q.gti = [[q.gi[i][j] * r for j in R3] for i in R3]
    q.Gd = [total(q.gti[i][j].D(j) for j in R3) * -1 for i in R3]
    q.Zt = [total(q.gti[i][j] * f["Z"][j] for j in R3) for i in R3]
    q.At = [[q.chi * (K[i][j] - g[i][j] * q.trK / 3) for j in R3] for i in R3]
    q.hD = [[total(q.gt[k][j] * q.Zt[k].D(i) for k in R3) for j in R3] for i in R3]  # hatD_i Z_j
    Ct = christoffel(q.gt, q.gti)
    low = [[[total(q.gt[k][l] * Ct[l][i][j] for l in R3) for j in R3] for i in R3] for k in R3]
    q.extra = [[total(q.Zt[k] * (low[i][j][k] + low[j][i][k]) for k in R3) for j in R3] for i in R3]
    Z = f["Z"]
    q.DZ = [[Z[j].D(i) - total(q.C[k][i][j] * Z[k] for k in R3) for j in R3] for i in R3]
    return q


def state(f, q):
    """The 22 evolved fields: chi, gt (6), Khat, At (6), Theta, Gamma (3), lapse, shift (3)."""
    return [q.chi] + [q.gt[i][j] for i, j in S6] + [q.trK - f["T"] * 2] + [q.At[i][j] for i, j in S6] + [f["T"]] + [q.Gd[i] + q.Zt[i] * 2 for i in R3] + [f["a"]] + list(f["b"])


def rates(f, q, kind, evolved_ricci, k1, k2, lapse, shift, eta, coef):
    """d_t of the 22 fields at the point; k1 is the number that stands in the equations there (divided by the lapse or not)."""
    g, K, T, Z, a, b = f["g"], f["K"], f["T"], f["Z"], f["a"], f["b"]
    rho, Si, Sij = f["rho"], f["Si"], f["Sij"]
    gi = q.gi
    adv = lambda u: total(b[k] * u.D(k) for k in R3)
    zero = Jet.const(SP, 0)
    base = [[-q.DDa[i][j] + a * (q.R[i][j] - q.K2[i][j] * 2) + q.LK[i][j] for j in R3] for i in R3]
    matter = [[a * (g[i][j] * (q.S - rho) - Sij[i][j] * 2) * (4 * PI) for j in R3] for i in R3]
    if kind == "ccz4":
        Kdot = [[base[i][j] + a * (q.DZ[i][j] + q.DZ[j][i] + (q.trK - T * 2) * K[i][j] - T * g[i][j] * (k1 * (1 + k2))) + matter[i][j] for j in R3] for i in R3]
        divZ = total(gi[i][j] * q.DZ[i][j] for i in R3 for j in R3)
        Zup = [total(gi[i][j] * Z[j] for j in R3) for i in R3]
        Tdot = a * mp.mpf(0.5) * (q.Rs + divZ * 2 + (q.trK - T * 2) * q.trK - q.KK - T * (2 * k1 * (2 + k2)) - rho * (16 * PI)) - total(Zup[j] * a.D(j) for j in R3) + adv(T)
        Zdot = [a * (q.M[i] + T.D(i) - total(q.Kmix[j][i] * Z[j] for j in R3) * 2 - Z[i] * k1 - Si[i] * (8 * PI)) - T * a.D(i) + total(b[k] * Z[i].D(k) + Z[k] * b[k].D(i) for k in R3) for i in R3]
    elif kind == "z4c":
        more = q.extra if evolved_ricci else [[zero] * 3 for _ in R3]
        Kdot = [[base[i][j] + a * (q.hD[i][j] + q.hD[j][i] + more[i][j] + q.trK * K[i][j] - T * g[i][j] * (k1 * (1 + k2))) + matter[i][j] for j in R3] for i in R3]
        div = total(gi[i][j] * (q.hD[i][j] + more[i][j] * mp.mpf(0.5)) for i in R3 for j in R3)
        Tdot = a * (q.H * mp.mpf(0.5) + div - T * (k1 * (2 + k2))) + adv(T)
        Ztdot = [a * total(q.gti[i][j] * (q.M[j] - Si[j] * (8 * PI) + T.D(j) - Z[j] * (2 * k1)) for j in R3) + adv(q.Zt[i]) for i in R3]
    else:
        div = total(gi[m][n] * q.hD[m][n] for m in R3 for n in R3)
        Kdot = [[base[i][j] + a * (q.hD[i][j] + q.hD[j][i] + q.trK * K[i][j]) + matter[i][j] - a * g[i][j] / 3 * (q.H + div * 2) for j in R3] for i in R3]
        Tdot = zero
        Ztdot = [a * total(q.gti[i][j] * (q.M[j] - Si[j] * (8 * PI)) for j in R3) + adv(q.Zt[i]) for i in R3]
    # the chain rule
    chidot = q.chi * total(gi[i][j] * q.gdot[i][j] for i in R3 for j in R3) / -3
    gtdot = [[chidot * g[i][j] + q.chi * q.gdot[i][j] for j in R3] for i in R3]
    trKdot = total(gi[i][j] * Kdot[i][j] for i in R3 for j in R3) - total(q.Kup[i][j] * q.gdot[i][j] for i in R3 for j in R3)
    Atdot = [[chidot * (K[i][j] - g[i][j] * q.trK / 3) + q.chi * (Kdot[i][j] - q.gdot[i][j] * q.trK / 3 - g[i][j] * trKdot / 3) for j in R3] for i in R3]
    gtidot = [[total(q.gti[i][m] * gtdot[m][n] * q.gti[n][j] for m in R3 for n in R3) * -1 for j in R3] for i in R3]
    Gddot = [total(gtidot[i][j].D(j) for j in R3) * -1 for i in R3]
    if kind == "ccz4":
        Ztdot = [total(gtidot[i][j] * Z[j] + q.gti[i][j] * Zdot[j] for j in R3) for i in R3]
    Gdot = [Gddot[i] + Ztdot[i] * 2 for i in R3]
    Khat = q.trK - T * 2
    Khatdot = trKdot - Tdot * 2
    # the gauge
    if lapse == "1+log":
        adot = a * Khat * -2 + adv(a)
    elif lapse == "harmonic":
        adot = a * a * Khat * -1 + adv(a)
    else:
        adot = zero
    if shift == "gamma-driver":
        bdot = [(q.Gd[i] + q.Zt[i] * 2) * mp.mpf(coef) - b[i] * mp.mpf(eta) + adv(b[i]) for i in R3]
    elif shift == "harmonic":
        # d_mu(sqrt(-g) g^{mu j}) = 0 for the physical metric: with w = sqrt(g)/a, d_t w = d_i(w b^i) and
        # d_t(w b^j) = -d_i(a sqrt(g) (g^ij - b^i b^j/a^2)); the evolved G^i in the metric's place adds a^2 chi 2 Zt^i
        sg = q.det.pow(mp.mpf(0.5))
        w = sg / a
        ra2 = (a * a).pow(-1)
        wdot = total((w * b[i]).D(i) for i in R3)
        bdot = []
        for j in R3:
            flux = total((a * sg * (gi[i][j] - b[i] * b[j] * ra2)).D(i) for i in R3)
            bdot.append((flux * -1 - wdot * b[j]) / w + a * a * q.chi * q.Zt[j] * 2)
    else:
        bdot = [zero] * 3
    return [x.x for x in [chidot] + [gtdot[i][j] for i, j in S6] + [Khatdot] + [Atdot[i][j] for i, j in S6] + [Tdot] + Gdot + [adot] + bdot]


FORMS = [("ccz4", "ccz4", "evolved"), ("z4cc", "ccz4", "evolved"), ("z4c", "z4c", "evolved"), ("z4c", "z4c", "from-metric"), ("bssn", "bssn", "from-metric")]
GAUGES = [("1+log", "gamma-driver", 2.0, 0.75), ("1+log", "gamma-driver", 1.3, 1.0), ("harmonic", "harmonic", 2.0, 0.75), ("frozen", "frozen", 2.0, 0.75)]
DAMPINGS = [(0.0, 0.0, 0), (0.37, 0.0, 0), (0.37, -0.6, 0), (0.37, 0.45, 1)]


def main():
    out = File("z4.txt", SEED, """Right-hand sides of Z4c, CCZ4, Z4cc and BSSN at random points off the constraint surface.
u: chi, gt (xx xy xz yy yz zz), Khat, At (6), Theta, Gamma (3), lapse, shift (3); d1: d_x, d_y, d_z of the 22 fields;
d2: d_xx, d_xy, d_xz, d_yy, d_yz, d_zz of the 22 fields; matter: rho, S_i, S_ij (6), S; rates: d_t of the 22 fields.""")
    for n in range(STATES):
        for theta in (True, False):
            f = fields(Random(SEED + n), theta)
            q = geometry3(f)
            u = state(f, q)
            out.point("state", number=str(n), theta=str(int(theta)))
            out.put("u", [x.x for x in u])
            out.put("d1", [x.D(k).x for k in R3 for x in u])
            out.put("d2", [x.D(k).D(l).x for k, l in S6 for x in u])
            out.put("matter", [f["rho"].x] + [s.x for s in f["Si"]] + [f["Sij"][i][j].x for i, j in S6] + [q.S.x])
            for m, (form, kind, rg) in enumerate(FORMS):
                if (form == "bssn") == theta:
                    continue
                for d, (k1, k2, div) in enumerate(DAMPINGS):
                    lapse, shift, eta, coef = GAUGES[(n + m + d) % 4]
                    k = mp.mpf(k1) / f["a"].x if div else mp.mpf(k1)
                    out.point("case", formulation=form, ricci=rg, lapse=lapse, shift=shift, eta=eta, coefficient=coef, kappa1=k1, kappa2=k2, by_lapse=str(div))
                    out.put("rates", rates(f, q, kind, rg == "evolved", k, mp.mpf(k2), lapse, shift, eta, coef))
    out.close()


if __name__ == "__main__":
    main()
