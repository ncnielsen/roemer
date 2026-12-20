"""Boosted Kerr–Schild metrics and their 3+1 quantities (stage 1 of the moving-excision study).

g_ab = eta_ab + sum_holes 2 H l_a l_b with, in each hole's rest frame (spin along z),
  H = M r^3 / (r^4 + a^2 z^2),  l = (1, (r x + a y)/(r^2 + a^2), (r y - a x)/(r^2 + a^2), z / r),
and r the Kerr–Schild radius, (x^2 + y^2)/(r^2 + a^2) + z^2/r^2 = 1. A hole moving with velocity v (any direction) is
the Lorentz-boosted metric; l stays null, so for one hole g^ab = eta^ab - 2 H l^a l^b exactly. Superposed holes are
inverted numerically. Evaluated at lab time t = 0 with the hole's centre at `centre`.
"""
import numpy as np

ETA = np.diag([-1.0, 1.0, 1.0, 1.0])


def boost_matrix(v):
    """L[mu, nu] = d x'^mu / d x^nu for the rest frame x' of a hole moving with 3-velocity v in the lab."""
    v = np.asarray(v, float)
    s = np.linalg.norm(v)
    L = np.eye(4)
    if s == 0.0:
        return L
    g = 1.0 / np.sqrt(1.0 - s * s)
    n = v / s
    L[0, 0] = g
    L[0, 1:] = -g * v
    L[1:, 0] = -g * v
    L[1:, 1:] = np.eye(3) + (g - 1.0) * np.outer(n, n)
    return L


def ks_rest(xp, yp, zp, M, a):
    """H and the covector l'_mu in the rest frame. Returns H, r, l (shape (4, ...))."""
    rho2 = xp * xp + yp * yp + zp * zp
    b = rho2 - a * a
    r2 = 0.5 * (b + np.sqrt(b * b + 4.0 * a * a * zp * zp))
    r = np.sqrt(np.maximum(r2, 1e-300))
    H = M * r**3 / (r**4 + a * a * zp * zp)
    l = np.stack([np.ones_like(r), (r * xp + a * yp) / (r2 + a * a), (r * yp - a * xp) / (r2 + a * a), zp / r])
    return H, r, l


def hole_terms(x, y, z, M, a, v, centre):
    """H, rest-frame r, and the lab covector l_mu of one boosted hole at lab time 0."""
    L = boost_matrix(v)
    X = np.stack([np.zeros_like(x), x - centre[0], y - centre[1], z - centre[2]])
    Xp = np.tensordot(L, X, axes=1)
    H, r, lp = ks_rest(Xp[1], Xp[2], Xp[3], M, a)
    l = np.tensordot(L.T, lp, axes=1)  # l_mu = (dx'^nu/dx^mu) l'_nu
    return H, r, l


def adm_from_inverse(ginv):
    """alpha, beta^i, gamma^{ij} from g^{ab} (leading axes 4, 4)."""
    alpha2 = -1.0 / ginv[0, 0]
    beta = -ginv[0, 1:] / ginv[0, 0]
    gam_up = ginv[1:, 1:] + beta[:, None] * beta[None, :] / alpha2
    return np.sqrt(alpha2), beta, gam_up


def single_hole_adm(x, y, z, M, a, v, centre):
    H, r, l = hole_terms(x, y, z, M, a, v, centre)
    lu = np.tensordot(ETA, l, axes=1)
    ginv = ETA.reshape(4, 4, *([1] * x.ndim)) - 2.0 * H * lu[:, None] * lu[None, :]
    al, be, gu = adm_from_inverse(ginv)
    return al, be, gu, r


def superposed_adm(x, y, z, holes):
    """holes: list of (M, a, v, centre). Returns alpha, beta, gamma^ij, the list of rest-frame radii and the mask of
    valid points (Lorentzian, spacelike slice). On the axis of two holes at rest the (t, x) block has determinant
    -1 + 16 H1 H2, so the superposition is Riemannian where r1 r2 < 16 M^2."""
    g = np.broadcast_to(ETA.reshape(4, 4, *([1] * x.ndim)), (4, 4) + x.shape).copy()
    radii = []
    for M, a, v, c in holes:
        H, r, l = hole_terms(x, y, z, M, a, v, c)
        g += 2.0 * H * l[:, None] * l[None, :]
        radii.append(r)
    gm = np.moveaxis(g, (0, 1), (-2, -1))
    # The sum of two Kerr–Schild terms need not be Lorentzian deep inside a hole (near its singularity, where H is
    # large): such points (and non-finite ones) are marked invalid; they must be excised.
    finite = np.all(np.isfinite(gm), axis=(-2, -1))
    gm = np.where(finite[..., None, None], gm, np.diag([-1.0, 1, 1, 1]))
    lorentz = np.linalg.det(gm) < 0
    gm = np.where(lorentz[..., None, None], gm, np.diag([-1.0, 1, 1, 1]))
    ginv = np.moveaxis(np.linalg.inv(gm), (-2, -1), (0, 1))
    al, be, gu = adm_from_inverse(ginv)
    spd = np.all(np.linalg.eigvalsh(np.moveaxis(gm[..., 1:, 1:], (-2, -1), (-2, -1))) > 0, axis=-1)
    valid = finite & lorentz & spd & (ginv[0, 0] < 0)
    return al, be, gu, radii, valid


def r_plus(M, a):
    return M + np.sqrt(M * M - a * a)
