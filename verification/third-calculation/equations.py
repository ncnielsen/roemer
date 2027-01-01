"""The BSSN equations in vacuum with moving-puncture gauge, term by term.

Every formula is written once, here, for any kind of number: arrays, or the
symbols of `compile.py`, which turn the same lines into fast code.

Sources (the numbers of the equations are those of the printed or arXiv text)
  BS    Baumgarte and Shapiro, Numerical Relativity (2010), chapter 11.5
  B09   Brown, Diener, Sarbach, Schnetter and Tiglio, arXiv:0809.3533
  C06   Campanelli, Lousto, Marronetti and Zlochower, gr-qc/0511048
  M06   van Meter, Baker, Koppitz and Choi, gr-qc/0605030 (the gauge)

`D` gives the fields and their derivatives:
  D.f(n)        the field n
  D.d1(n, a)    its first derivative along axis a
  D.d2(n, a, b) its second derivative
  D.advect(n, beta)  beta^a d_a of the field, with the leaning formula
  D.dissipate(n)     the dissipation
"""
import numpy as np

# The order of the fields in every array.
CONF = 0
METRIC = [[1, 2, 3], [2, 4, 5], [3, 5, 6]]
CURV = [[7, 8, 9], [8, 10, 11], [9, 11, 12]]
TRK = 13
GAMMA = [14, 15, 16]
ALPHA = 17
BETA = [18, 19, 20]
NF = 21
NAMES = ["conf", "gxx", "gxy", "gxz", "gyy", "gyz", "gzz",
         "Axx", "Axy", "Axz", "Ayy", "Ayz", "Azz", "trK",
         "Gx", "Gy", "Gz", "alpha", "bx", "by", "bz"]
PAIRS = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)]
R3 = range(3)

TERMS = ["extrinsic_curvature", "lapse_second_derivatives", "lapse_gradient",
         "ricci_conformal_metric", "ricci_gamma", "ricci_conformal_factor",
         "curvature_squared", "gamma_momentum", "shift_stretching",
         "shift_divergence", "shift_second_derivatives", "gauge",
         "gauge_damping", "advection", "dissipation"]


def total(items):
    """Sum in the order given, without a starting zero."""
    items = list(items)
    s = items[0]
    for x in items[1:]:
        s = s + x
    return s


def sym(fun):
    """A symmetric 3 x 3 table from its six different entries."""
    m = [[None] * 3 for _ in R3]
    for i, j in PAIRS:
        m[i][j] = m[j][i] = fun(i, j)
    return m


def inverse(g, divide=True):
    """Inverse of a symmetric matrix: cofactors, divided by the determinant
    or, if `divide` is false, not divided (right when the determinant is 1)."""
    c = [[None] * 3 for _ in R3]
    c[0][0] = g[1][1] * g[2][2] - g[1][2] * g[1][2]
    c[0][1] = g[0][2] * g[1][2] - g[0][1] * g[2][2]
    c[0][2] = g[0][1] * g[1][2] - g[0][2] * g[1][1]
    c[1][1] = g[0][0] * g[2][2] - g[0][2] * g[0][2]
    c[1][2] = g[0][1] * g[0][2] - g[0][0] * g[1][2]
    c[2][2] = g[0][0] * g[1][1] - g[0][1] * g[0][1]
    if divide:
        det = g[0][0] * c[0][0] + g[0][1] * c[0][1] + g[0][2] * c[0][2]
        for i, j in PAIRS:
            c[i][j] = c[i][j] / det
    for i, j in PAIRS:
        c[j][i] = c[i][j]
    return c


def geometry(D, variable, divide):
    """Inverse metric, connection, conformal factor and its derivatives."""
    G = {}
    g = sym(lambda i, j: D.f(METRIC[i][j]))
    gu = inverse(g, divide)
    dg = [sym(lambda i, j: D.d1(METRIC[i][j], k)) for k in R3]  # dg[k][i][j]
    # Connection of the conformal metric, first index down (BS 2.143 and the
    # usual definition): Gamma_kij = (d_i g_kj + d_j g_ki - d_k g_ij) / 2.
    Gd = [sym(lambda i, j: 0.5 * (dg[i][k][j] + dg[j][k][i] - dg[k][i][j]))
          for k in R3]
    Gu = [sym(lambda i, j: total(gu[k][l] * Gd[l][i][j] for l in R3))
          for k in R3]
    # BS 11.40, the first form: G^i = g^jk Gamma^i_jk, from the metric.
    Gm = [total(gu[j][k] * Gu[i][j][k] for j in R3 for k in R3) for i in R3]
    c = D.f(CONF)
    dc = [D.d1(CONF, i) for i in R3]
    if variable == "chi":
        # C06, text before (1): chi = exp(-4 phi), so that
        # d phi = -d chi / (4 chi).
        em4 = c
        over = 1.0 / c
        dp = [-0.25 * over * dc[i] for i in R3]
        ddp = sym(lambda i, j: -0.25 * over * D.d2(CONF, i, j)
                  + 4.0 * dp[i] * dp[j])
    else:
        em4 = D.exp(-4.0 * c)
        dp = dc
        ddp = sym(lambda i, j: D.d2(CONF, i, j))
    G.update(g=g, gu=gu, dg=dg, Gd=Gd, Gu=Gu, Gm=Gm, em4=em4, dp=dp, ddp=ddp)
    return G


def ricci(D, G, dGamma):
    """The three parts of the Ricci tensor. `dGamma[j][k]` is d_j G^k."""
    g, gu, Gd, Gu, Gm, dp = (G[x] for x in ("g", "gu", "Gd", "Gu", "Gm", "dp"))
    # BS 11.54 = B09 (11) = C06 (7):
    # -1/2 g^lm d_l d_m g_ij
    #   + g^lm (2 Gamma^k_l(i Gamma_j)km + Gamma^k_im Gamma_klj)
    # mixed up: GG[m][k][i] = g^lm Gamma^k_li
    GG = [[[total(gu[l][m] * Gu[k][l][i] for l in R3) for i in R3]
           for k in R3] for m in R3]

    def metric_part(i, j):
        wave = total((1.0 if l == m else 2.0) * gu[l][m]
                     * D.d2(METRIC[i][j], l, m) for l, m in PAIRS)
        squares = total(GG[m][k][i] * Gd[j][k][m] + GG[m][k][j] * Gd[i][k][m]
                        + GG[m][k][j] * Gd[k][i][m]
                        for k in R3 for m in R3)
        return -0.5 * wave + squares

    # BS 11.54: g_k(i d_j) G^k + G^k Gamma_(ij)k. The evolved G^k where it is
    # differentiated, the one from the metric where it is not.
    def gamma_part(i, j):
        return total(0.5 * (g[k][i] * dGamma[j][k] + g[k][j] * dGamma[i][k])
                     + 0.5 * Gm[k] * (Gd[i][j][k] + Gd[j][i][k]) for k in R3)

    # B09 (12) = C06 (6): -2 D_i D_j phi - 2 g_ij D^k D_k phi
    #                     + 4 D_i phi D_j phi - 4 g_ij D^k phi D_k phi
    DDp = sym(lambda i, j: G["ddp"][i][j]
              - total(Gu[k][i][j] * dp[k] for k in R3))
    lap = total(gu[k][l] * DDp[k][l] for k in R3 for l in R3)
    sq = total(gu[k][l] * dp[k] * dp[l] for k in R3 for l in R3)

    def factor_part(i, j):
        return (-2.0 * DDp[i][j] - 2.0 * g[i][j] * lap
                + 4.0 * dp[i] * dp[j] - 4.0 * g[i][j] * sq)

    return sym(metric_part), sym(gamma_part), sym(factor_part)


def rates(D, variable="chi", divide=True, eta=1.0, lapse_trace="contracted"):
    """All terms of all rates: a dictionary term -> {field number: value}.
    `lapse_trace`: the form of the second derivatives of the lapse, see there."""
    T = {t: {} for t in TERMS}
    G = geometry(D, variable, divide)
    g, gu, Gu, Gm, em4, dp = (G[x] for x in ("g", "gu", "Gu", "Gm", "em4", "dp"))
    A = sym(lambda i, j: D.f(CURV[i][j]))
    K = D.f(TRK)
    al = D.f(ALPHA)
    be = [D.f(BETA[i]) for i in R3]
    dal = [D.d1(ALPHA, i) for i in R3]
    dK = [D.d1(TRK, i) for i in R3]
    dbe = [[D.d1(BETA[i], j) for i in R3] for j in R3]      # dbe[j][i] = d_j b^i
    div = total(dbe[i][i] for i in R3)
    Am = [[total(gu[i][k] * A[k][j] for k in R3) for j in R3] for i in R3]
    Au = sym(lambda i, j: total(Am[i][k] * gu[k][j] for k in R3))

    def trace(S):
        return total(gu[k][l] * S[k][l] for k in R3 for l in R3)

    def trace_free(S):
        # BS below 11.53: S_ij - g_ij S / 3; the conformal factors cancel.
        t = trace(S) / 3.0
        return sym(lambda i, j: S[i][j] - g[i][j] * t)

    # Conformal factor. BS 11.50, or C06 (2) for chi.
    if variable == "chi":
        c = D.f(CONF)
        T["extrinsic_curvature"][CONF] = 2.0 / 3.0 * c * al * K
        T["shift_divergence"][CONF] = -2.0 / 3.0 * c * div
    else:
        T["extrinsic_curvature"][CONF] = -1.0 / 6.0 * al * K
        T["shift_divergence"][CONF] = 1.0 / 6.0 * div

    # Conformal metric. BS 11.51 = B09 (8).
    for i, j in PAIRS:
        n = METRIC[i][j]
        T["extrinsic_curvature"][n] = -2.0 * al * A[i][j]
        T["shift_stretching"][n] = total(g[i][k] * dbe[j][k]
                                         + g[k][j] * dbe[i][k] for k in R3)
        T["shift_divergence"][n] = -2.0 / 3.0 * g[i][j] * div

    # Second covariant derivatives of the lapse with the physical metric.
    # B09 (9), without its sign: D_i D_j alpha - 4 d_(i phi d_j) alpha, where
    # the trace part 2 g_ij d^k phi d_k alpha is needed for the trace, B09 (4).
    cross = total(gu[k][l] * dp[k] * dal[l] for k in R3 for l in R3)
    DDa = sym(lambda i, j: D.d2(ALPHA, i, j)
              - total(Gu[k][i][j] * dal[k] for k in R3)
              - 2.0 * (dp[i] * dal[j] + dp[j] * dal[i])
              + 2.0 * g[i][j] * cross)

    if lapse_trace == "contracted":
        # The whole tensor, contracted number by number.
        DDa_free = DDa
    else:
        # "reduced": g^ij g_ij = 3 is put in by hand, which is right when
        # det g = 1. The trace is then that of B09 (4),
        #   g^ij (d_i d_j alpha + 2 d_i phi d_j alpha) - G^k d_k alpha,
        # with G^k from the metric, and the part of D_i D_j alpha that is
        # proportional to g_ij is left out of the trace-free part, as in B09 (9).
        DDa_free = sym(lambda i, j: D.d2(ALPHA, i, j)
                       - total(Gu[k][i][j] * dal[k] for k in R3)
                       - 2.0 * (dp[i] * dal[j] + dp[j] * dal[i]))
        lap_a = (total(gu[i][j] * (D.d2(ALPHA, i, j) + 2.0 * dp[i] * dal[j])
                       for i in R3 for j in R3)
                 - total(Gm[k] * dal[k] for k in R3))

    # Trace-free curvature. BS 11.53 = B09 (9) = C06 (3).
    dGamma = [[D.d1(GAMMA[k], j) for k in R3] for j in R3]
    parts = dict(zip(("ricci_conformal_metric", "ricci_gamma",
                      "ricci_conformal_factor"), ricci(D, G, dGamma)))
    for name, S in parts.items():
        tf = trace_free(S)
        for i, j in PAIRS:
            T[name][CURV[i][j]] = em4 * al * tf[i][j]
    tf = trace_free(DDa_free)
    for i, j in PAIRS:
        n = CURV[i][j]
        T["lapse_second_derivatives"][n] = -em4 * tf[i][j]
        T["curvature_squared"][n] = al * (
            K * A[i][j] - 2.0 * total(A[i][k] * Am[k][j] for k in R3))
        T["shift_stretching"][n] = total(A[i][k] * dbe[j][k]
                                         + A[k][j] * dbe[i][k] for k in R3)
        T["shift_divergence"][n] = -2.0 / 3.0 * A[i][j] * div

    # Trace of the curvature. BS 11.52 = B09 (4): the Hamiltonian constraint
    # has already removed the Ricci scalar.
    T["lapse_second_derivatives"][TRK] = -em4 * (
        trace(DDa) if lapse_trace == "contracted" else lap_a)
    T["curvature_squared"][TRK] = al * (
        total(Au[i][j] * A[i][j] for i in R3 for j in R3) + K * K / 3.0)

    # Conformal connection functions. BS 11.43 = C06 (5) = B09 (10) with m = 1.
    for i in R3:
        n = GAMMA[i]
        T["lapse_gradient"][n] = -2.0 * total(Au[i][j] * dal[j] for j in R3)
        T["gamma_momentum"][n] = 2.0 * al * (
            total(Gu[i][j][k] * Au[j][k] for j in R3 for k in R3)
            - 2.0 / 3.0 * total(gu[i][j] * dK[j] for j in R3)
            + 6.0 * total(Au[i][j] * dp[j] for j in R3))
        # The functions without a derivative: from the metric.
        T["shift_stretching"][n] = -total(Gm[j] * dbe[j][i] for j in R3)
        T["shift_divergence"][n] = 2.0 / 3.0 * Gm[i] * div
        T["shift_second_derivatives"][n] = (
            total((1.0 if j == k else 2.0) * gu[j][k] * D.d2(BETA[i], j, k)
                  for j, k in PAIRS)
            + total(gu[i][j] * total(D.d2(BETA[k], j, k) for k in R3)
                    for j in R3) / 3.0)

    # Gauge. C06 (10) for the lapse, M06 (26) for the shift, B = evolved G.
    T["gauge"][ALPHA] = -2.0 * al * K
    for i in R3:
        T["gauge"][BETA[i]] = 0.75 * D.f(GAMMA[i])
        T["gauge_damping"][BETA[i]] = -eta * be[i]

    # Advection (the Lie derivatives of BS 11.50 to 11.53 and 11.43, and the
    # gauge) and dissipation, on every field.
    for n in range(NF):
        T["advection"][n] = D.advect(n, be)
        T["dissipation"][n] = D.dissipate(n)
    return T


def summed(T):
    """The whole rate of every field, added in the order of TERMS."""
    return [total(T[t][n] for t in TERMS if n in T[t]) for n in range(NF)]


def gamma_gradient_from_metric(D, G):
    """d_j of G^k = g^lm g^kn Gamma_nlm, from derivatives of the metric."""
    gu, dg, Gd, Gu = (G[x] for x in ("gu", "dg", "Gd", "Gu"))
    out = []
    for j in R3:
        dgu = sym(lambda a, b: -total(gu[a][p] * gu[b][q] * dg[j][p][q]
                                      for p in R3 for q in R3))
        low = [total(gu[l][m] * Gd[n][l][m] for l in R3 for m in R3) for n in R3]
        dlow = [total(dgu[l][m] * Gd[n][l][m] + gu[l][m] * 0.5 * (
            D.d2(METRIC[n][m], j, l) + D.d2(METRIC[n][l], j, m)
            - D.d2(METRIC[l][m], j, n)) for l in R3 for m in R3) for n in R3]
        out.append([total(dgu[k][n] * low[n] + gu[k][n] * dlow[n] for n in R3)
                    for k in R3])
    return out


def hamiltonian(D, variable="chi", divide=True, connection="evolved"):
    """H = R + K^2 - K_ij K^ij = R + 2/3 K^2 - A_ij A^ij: twice B09 (13).
    `connection`: the G^k that is differentiated in R, "evolved" or "metric"."""
    G = geometry(D, variable, divide)
    gu = G["gu"]
    if connection == "metric":
        dGamma = gamma_gradient_from_metric(D, G)
    else:
        dGamma = [[D.d1(GAMMA[k], j) for k in R3] for j in R3]
    a, b, c = ricci(D, G, dGamma)
    R = G["em4"] * total(gu[i][j] * (a[i][j] + b[i][j] + c[i][j])
                         for i in R3 for j in R3)
    A = sym(lambda i, j: D.f(CURV[i][j]))
    Am = [[total(gu[i][k] * A[k][j] for k in R3) for j in R3] for i in R3]
    K = D.f(TRK)
    return R + 2.0 / 3.0 * K * K - total(Am[i][j] * Am[j][i]
                                         for i in R3 for j in R3)


class Given:
    """Fields and derivatives given as arrays (for the tests): f[n],
    d1[n][a], d2[n][a][b]. The advection uses the same first derivatives."""
    exp = staticmethod(np.exp)

    def __init__(self, f, d1, d2):
        self.F, self.D1, self.D2 = f, d1, d2

    def f(self, n):
        return self.F[n]

    def d1(self, n, a):
        return self.D1[n][a]

    def d2(self, n, a, b):
        return self.D2[n][a][b]

    def advect(self, n, beta):
        return total(beta[a] * self.D1[n][a] for a in R3)

    def dissipate(self, n):
        return 0.0 * self.F[n]
