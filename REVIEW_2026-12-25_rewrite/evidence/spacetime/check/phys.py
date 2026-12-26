"""Independent right-hand sides, written from the physical (tensor) form of the equations with exact derivatives.

ADM:   d_t g_ij = -2 a K_ij + L_b g_ij
Z4 (Bona et al. 2003, Alic et al. 2012, eqs 2-5):
  d_t K_ij = -D_iD_j a + a[R_ij + D_iZ_j + D_jZ_i - 2K_il K^l_j + (K - 2T)K_ij - k1(1+k2) T g_ij] - 8 pi a [S_ij - (S - rho) g_ij/2] + L_b K_ij
  d_t T    = a/2 [R + 2 D_jZ^j + (K - 2T)K - K_ijK^ij - 2 Z^j d_ja/a - 2 k1(2+k2) T - 16 pi rho] + b.d T
  d_t Z_i  = a [D_j(K_i^j - d_i^j K) + d_iT - 2K_i^jZ_j - T d_ia/a - k1 Z_i - 8 pi S_i] + L_b Z_i
Z4c (Bernuzzi & Hilditch 2010, Hilditch et al. 2013, eqs 1-4), with hatD_iZ_j = gam^(-1/3) g_kj d_i(gam^(1/3) Z^k):
  d_t K_ij = -D_iD_j a + a[R_ij - 2K_ikK^k_j + K K_ij + 2 hatD_(iZ_j) - k1(1+k2) T g_ij] + 4 pi a[g_ij(S-rho) - 2S_ij] + L_b K_ij
  d_t T    = a[ (R - K_ijK^ij + K^2)/2 - 8 pi rho + hatD_iZ^i - k1(2+k2) T] + b.d T
  d_t Zt^i = a gt^ij [M_j + d_jT - k1 Z_j] + b.d Zt^i ,  Zt^i = gt^ij Z_j = (G^i - G_d^i)/2
BSSN: ADM with -a H added to d_t K (Hamiltonian constraint), 2 a gt^ij M_j added to d_t G_d^i (momentum constraint) and the evolved G in the
  differentiated term of the conformal Ricci tensor.
Everything is then changed to chi, gt_ij, Khat, At_ij, T, G^i by the chain rule; nothing of the conformal equations is used."""
import numpy as np
from jets import *
S6 = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)]
R3 = range(3)
PI = np.pi
ZDAMP = 1.0  # factor of kappa_1 in the Z equation of Z4c (the conformal equation as published has 2)

def sym(c):  # 6 -> 3x3
    m = [[None] * 3 for _ in R3]
    for v, (i, j) in zip(c, S6): m[i][j] = v; m[j][i] = v
    return m

def inv3(g):
    d = g[0][0] * (g[1][1] * g[2][2] - g[1][2] * g[1][2]) - g[0][1] * (g[0][1] * g[2][2] - g[1][2] * g[0][2]) + g[0][2] * (g[0][1] * g[1][2] - g[1][1] * g[0][2])
    c = [[None] * 3 for _ in R3]
    for i in R3:
        for j in R3:
            a, b = [k for k in R3 if k != j], [k for k in R3 if k != i]
            minor = g[a[0]][b[0]] * g[a[1]][b[1]] - g[a[0]][b[1]] * g[a[1]][b[0]]
            c[i][j] = (minor if (i + j) % 2 == 0 else -minor) / d
    return c, d

def tsum(it):
    out = None
    for t in it: out = t if out is None else out + t
    return out

def christoffel(g, gi):
    return [[[tsum(gi[k][l] * (g[l][j].D(i) + g[l][i].D(j) - g[i][j].D(l)) for l in R3) * 0.5 for j in R3] for i in R3] for k in R3]

def ricci(C):
    return [[tsum(C[k][i][j].D(k) - C[k][i][k].D(j) for k in R3) + tsum(C[k][k][l] * C[l][i][j] - C[k][j][l] * C[l][i][k] for k in R3 for l in R3) for j in R3] for i in R3]

class Geo:
    pass

def geometry(f):
    """f: dict of jets g(3x3), K(3x3), T, Z(3, lower), a, b(3); matter rho, Si(3), Sij(3x3)"""
    q = Geo()
    g, K = f["g"], f["K"]
    q.gi, q.det = inv3(g)
    q.C = christoffel(g, q.gi)
    q.R = ricci(q.C)
    q.Rs = tsum(q.gi[i][j] * q.R[i][j] for i in R3 for j in R3)
    q.trK = tsum(q.gi[i][j] * K[i][j] for i in R3 for j in R3)
    q.Kmix = [[tsum(q.gi[i][k] * K[k][j] for k in R3) for j in R3] for i in R3]   # K^i_j
    q.Kup = [[tsum(q.Kmix[i][k] * q.gi[k][j] for k in R3) for j in R3] for i in R3]
    q.KK = tsum(q.Kup[i][j] * K[i][j] for i in R3 for j in R3)
    a, b = f["a"], f["b"]
    q.DDa = [[a.D(i).D(j) - tsum(q.C[k][i][j] * a.D(k) for k in R3) for j in R3] for i in R3]
    q.Lg = [[tsum(b[k] * g[i][j].D(k) + g[k][j] * b[k].D(i) + g[i][k] * b[k].D(j) for k in R3) for j in R3] for i in R3]
    q.LK = [[tsum(b[k] * K[i][j].D(k) + K[k][j] * b[k].D(i) + K[i][k] * b[k].D(j) for k in R3) for j in R3] for i in R3]
    # momentum constraint M_i = D_j (K^j_i - delta^j_i K)
    q.M = [tsum(q.Kmix[j][i].D(j) for j in R3) + tsum(q.C[j][j][l] * q.Kmix[l][i] - q.C[l][j][i] * q.Kmix[j][l] for j in R3 for l in R3) - q.trK.D(i) for i in R3]
    q.S = tsum(q.gi[i][j] * f["Sij"][i][j] for i in R3 for j in R3)
    q.H = q.Rs + q.trK * q.trK - q.KK - f["rho"] * (16 * PI)
    q.gdot = [[a * K[i][j] * (-2.0) + q.Lg[i][j] for j in R3] for i in R3]
    # conformal metric
    q.chi = q.det.pow(-1.0 / 3.0)
    q.gt = [[q.chi * g[i][j] for j in R3] for i in R3]
    q.gti = [[q.gi[i][j] / q.chi for j in R3] for i in R3]
    q.Gd = [tsum(q.gti[i][j].D(j) for j in R3) * (-1.0) for i in R3]
    q.Zt = [tsum(q.gti[i][j] * f["Z"][j] for j in R3) for i in R3]
    q.At = [[q.chi * (K[i][j] - g[i][j] * q.trK / 3.0) for j in R3] for i in R3]
    return q

def conformal_state(f, q):
    """the 22 evolved fields as jets"""
    return [q.chi] + [q.gt[i][j] for i, j in S6] + [q.trK - f["T"] * 2.0] + [q.At[i][j] for i, j in S6] + [f["T"]] + [q.Gd[i] + q.Zt[i] * 2.0 for i in R3] + [f["a"]] + list(f["b"])

def rates(f, q, kind, k1, k2, lapse, shift, eta, coef, ricci_gamma="published"):
    """d_t of the 22 fields at the point (jets; the constant parts are the values). kind: ccz4, z4c, bssn. k1 may be a number (at the point)."""
    g, K, T, Z, a, b = f["g"], f["K"], f["T"], f["Z"], f["a"], f["b"]
    rho, Si, Sij = f["rho"], f["Si"], f["Sij"]
    gi, C = q.gi, q.C
    if kind == "ccz4":
        DZ = [[Z[j].D(i) - tsum(C[k][i][j] * Z[k] for k in R3) for j in R3] for i in R3]
        Kdot = [[-q.DDa[i][j] + a * (q.R[i][j] + DZ[i][j] + DZ[j][i] - tsum(K[i][l] * q.Kmix[l][j] for l in R3) * 2.0 + (q.trK - T * 2.0) * K[i][j] - T * g[i][j] * (k1 * (1 + k2)))
                 - a * (Sij[i][j] - (q.S - rho) * g[i][j] * 0.5) * (8 * PI) + q.LK[i][j] for j in R3] for i in R3]
        divZ = tsum(gi[i][j] * DZ[i][j] for i in R3 for j in R3)
        Zup = [tsum(gi[i][j] * Z[j] for j in R3) for i in R3]
        Tdot = a * 0.5 * (q.Rs + divZ * 2.0 + (q.trK - T * 2.0) * q.trK - q.KK - T * (2 * k1 * (2 + k2)) - rho * (16 * PI)) - tsum(Zup[j] * a.D(j) for j in R3) + tsum(b[k] * T.D(k) for k in R3)
        Zdot = [a * (q.M[i] + T.D(i) - tsum(q.Kmix[j][i] * Z[j] for j in R3) * 2.0 - Z[i] * k1 - Si[i] * (8 * PI)) - T * a.D(i) + tsum(b[k] * Z[i].D(k) + Z[k] * b[k].D(i) for k in R3) for i in R3]
    elif kind == "z4c":
        hD = [[tsum(q.gt[k][j] * q.Zt[k].D(i) for k in R3) for j in R3] for i in R3]     # hat D_i Z_j
        if ricci_gamma == "evolved":   # Roemer's default: 2 Zt^k Gt_(ij)k more in the conformal Ricci tensor
            Ct = christoffel(q.gt, q.gti)
            Clow = [[[tsum(q.gt[k][l] * Ct[l][i][j] for l in R3) for j in R3] for i in R3] for k in R3]
            extra = [[tsum(q.Zt[k] * (Clow[i][j][k] + Clow[j][i][k]) for k in R3) for j in R3] for i in R3]
        else:
            extra = [[Jet.const(a.s, 0.0) for _ in R3] for _ in R3]
        Kdot = [[-q.DDa[i][j] + a * (q.R[i][j] + hD[i][j] + hD[j][i] + extra[i][j] - tsum(K[i][l] * q.Kmix[l][j] for l in R3) * 2.0 + q.trK * K[i][j] - T * g[i][j] * (k1 * (1 + k2)))
                 + a * (g[i][j] * (q.S - rho) - Sij[i][j] * 2.0) * (4 * PI) + q.LK[i][j] for j in R3] for i in R3]
        div = tsum(gi[i][j] * (hD[i][j] * 1.0 + extra[i][j] * 0.5) for i in R3 for j in R3)
        Tdot = a * (q.H * 0.5 + div - T * (k1 * (2 + k2))) + tsum(b[k] * T.D(k) for k in R3)
        Ztdot = [a * tsum(q.gti[i][j] * (q.M[j] - Si[j] * (8 * PI) + T.D(j) - Z[j] * (k1 * ZDAMP)) for j in R3) + tsum(b[k] * q.Zt[i].D(k) for k in R3) for i in R3]
    elif kind == "bssn":
        hD = [[tsum(q.gt[k][j] * q.Zt[k].D(i) for k in R3) for j in R3] for i in R3]
        Kdot = [[-q.DDa[i][j] + a * (q.R[i][j] + hD[i][j] + hD[j][i] - tsum(K[i][l] * q.Kmix[l][j] for l in R3) * 2.0 + q.trK * K[i][j])
                 + a * (g[i][j] * (q.S - rho) - Sij[i][j] * 2.0) * (4 * PI) + q.LK[i][j]
                 - a * g[i][j] / 3.0 * (q.H + tsum(gi[m][n] * hD[m][n] for m in R3 for n in R3) * 2.0) for j in R3] for i in R3]
        Tdot = Jet.const(a.s, 0.0)
        Ztdot = [a * tsum(q.gti[i][j] * (q.M[j] - Si[j] * (8 * PI)) for j in R3) + tsum(b[k] * q.Zt[i].D(k) for k in R3) for i in R3]
    chidot = q.chi * tsum(gi[i][j] * q.gdot[i][j] for i in R3 for j in R3) / (-3.0)
    gtdot = [[chidot * g[i][j] + q.chi * q.gdot[i][j] for j in R3] for i in R3]
    trKdot = tsum(gi[i][j] * Kdot[i][j] for i in R3 for j in R3) - tsum(q.Kup[i][j] * q.gdot[i][j] for i in R3 for j in R3)
    Atdot = [[chidot * (K[i][j] - g[i][j] * q.trK / 3.0) + q.chi * (Kdot[i][j] - q.gdot[i][j] * q.trK / 3.0 - g[i][j] * trKdot / 3.0) for j in R3] for i in R3]
    gtidot = [[tsum(q.gti[i][m] * gtdot[m][n] * q.gti[n][j] for m in R3 for n in R3) * (-1.0) for j in R3] for i in R3]
    Gddot = [tsum(gtidot[i][j].D(j) for j in R3) * (-1.0) for i in R3]
    if kind == "ccz4":
        Ztdot = [tsum(gtidot[i][j] * Z[j] + q.gti[i][j] * Zdot[j] for j in R3) for i in R3]
    Gdot = [Gddot[i] + Ztdot[i] * 2.0 for i in R3]
    Khat = q.trK - T * 2.0
    Khatdot = trKdot - Tdot * 2.0
    # gauge
    adv = lambda u: tsum(b[k] * u.D(k) for k in R3)
    zero = Jet.const(a.s, 0.0)
    if lapse == "1+log": adot = a * Khat * (-2.0) + adv(a)
    elif lapse == "harmonic": adot = a * a * Khat * (-1.0) + adv(a)
    else: adot = zero
    G = [q.Gd[i] + q.Zt[i] * 2.0 for i in R3]
    if shift == "gamma": bdot = [G[i] * coef - b[i] * eta + adv(b[i]) for i in R3]
    elif shift == "harmonic":
        # from d_mu(sqrt(-g) g^{mu j}) = 0 for the physical metric; the evolved G^i in place of the metric's adds a^2 chi 2 Zt^i
        sg = q.det.pow(0.5)
        bdot = []
        # harmonic coordinates: d_t(w) = d_i(w b^i) and d_t(w b^j) = -d_i(a sg (g^ij - b^i b^j/a^2)), w = sg/a
        w = sg / a
        wdot = tsum((w * b[i]).D(i) for i in R3)
        for j in R3:
            flux = tsum((a * sg * (gi[i][j] - b[i] * b[j] / (a * a))).D(i) for i in R3)
            bdot.append((flux * (-1.0) - wdot * b[j]) / w)
        bdot = [bdot[j] + a * a * q.chi * q.Zt[j] * 2.0 for j in R3]
    else: bdot = [zero] * 3
    return [chidot] + [gtdot[i][j] for i, j in S6] + [Khatdot] + [Atdot[i][j] for i, j in S6] + [Tdot] + Gdot + [adot] + bdot
