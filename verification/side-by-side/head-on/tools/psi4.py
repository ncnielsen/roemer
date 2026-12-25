"""Weyl scalar Psi4 and its spin-weight -2 modes on spheres from 3+1 data.

Written from equations in papers only; no numerical-relativity source was read.

PAPERS AND EQUATIONS
  [BR]  Bishop & Rezzolla, "Extraction of Gravitational Waves in Numerical
        Relativity", arXiv:1606.02532: eq. (84) K_ij = -1/2 L_n gamma_ij;
        (97) tetrad normalisation; (102) Psi4 = -C(n,mbar,n,mbar);
        (103) Psi4 = d_t^2 (h_plus - i h_cross); (104) Psi4 in 3+1 quantities;
        (105) the mode integral.
  [B08] Bruegmann et al., gr-qc/0610128: eq. (28) the same Psi4; (30)-(33) the
        Gram-Schmidt triad and the null tetrad; (34)-(36) Gauss-Codazzi-Mainardi;
        (39) the mode integral.
  [F05] Fiske et al., gr-qc/0503100: eqs. (2), (3a)-(3c), same definitions.
  [A07] Ajith et al., arXiv:0709.0093: eqs. (II.7)-(II.13) the harmonics;
        (II.5) Psi4 = h_plus'' - i h_cross''.
  Also read, not followed: Baker, Campanelli & Lousto, gr-qc/0104063 (a
  Kinnersley tetrad for a Kerr background).

CONVENTIONS
  Signature (-+++), Riemann sign with R_{0i0j} = -1/2 h_ij'' for a weak TT wave.
  K_ij = -1/2 L_n gamma_ij, so an expanding space has negative trace K.
  E_ij = R_ij + K K_ij - K_ik K^k_j                     (vacuum; [B08] 36, [F05] 3c)
  B_ij = eps_i^{kl} D_k K_lj, symmetrised               (vacuum; curl term of [BR] 104)
         eps_{xyz} = +sqrt(det gamma).  The antisymmetric part is the momentum
         constraint and is dropped.
  Orthonormal triad (e_r, e_theta, e_phi), right-handed.  l = (N + e_r)/sqrt2,
  n = (N - e_r)/sqrt2, m = (e_theta + i e_phi)/sqrt2, N the unit normal.
  Psi4 = -C(n,mbar,n,mbar) = (-E_ij + i B_ij) mbar^i mbar^j          ([BR] 104)
       = h_plus'' - i h_cross''  for an outgoing wave, with
         h_plus = (h_thth - h_phph)/2, h_cross = h_thph.
  For an outgoing wave -E and iB each give half of it; for an ingoing wave they
  cancel at leading order.
  Other codes differ: opposite overall sign (Psi4 = +C(n,mbar,n,mbar), noted by
  [BR] of Alcubierre's book), the complex conjugate (m for mbar, or a left-handed
  triad), a factor 2 or 1/2 (n not of 1/sqrt2 normalisation, e.g. Kinnersley).
  A flipped sign of K_ij flips B only: outgoing and ingoing waves are exchanged.

  Gram-Schmidt order, default as [B08] eq. (30): first phi = (-y, x, 0), then the
  radial x^i, then theta.  tetrad_order="r_theta_phi" starts from the radial
  vector instead.  All three are coordinate vectors with upper index, made
  orthonormal with the physical metric.  The orders differ only at (wave x wave)
  or (background x distortion) order.

  Harmonics: [A07] (II.7), Condon-Shortley phase inside Y_lm, i.e.
  -2Y_22 = sqrt(5/64pi)(1+cos th)^2 e^{2i phi}, -2Y_20 = sqrt(15/32pi) sin^2 th,
  -2Y_21 = +sqrt(5/16pi) sin th (1+cos th) e^{i phi}.  [B08] eq. (42) prints
  -2Y_2+-1 with the opposite sign: modes of odd m then change sign.
  psi_lm = integral conj(-2Y_lm) Psi4 dOmega.  It is Psi4, NOT r*Psi4.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "4")          # holds if numpy is not loaded yet
from math import factorial, pi, sqrt
import numpy as np

# centred differences: offsets 1..n, f'(0) = sum c_k (f_k - f_-k)/h,
# f''(0) = [d_0 f_0 + sum d_k (f_k + f_-k)]/h^2
_FD = {4: ([2/3, -1/12], -5/2, [4/3, -1/12]),
       6: ([3/4, -3/20, 1/60], -49/18, [3/2, -3/20, 1/90])}
_PAIRS = ((0, 1), (0, 2), (1, 2))
_LC = np.zeros((3, 3, 3))
for _i, _j, _k in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
    _LC[_i, _j, _k], _LC[_i, _k, _j] = 1.0, -1.0


def _stencil(order):
    """Offsets [S,3] and weights: w1[3,S] for d_a, w2[3,3,S] for d_a d_b (h = 1)."""
    c1, d0, d2 = _FD[order]
    n = len(c1)
    f1 = {k: c1[k-1] for k in range(1, n+1)}
    f1.update({-k: -c1[k-1] for k in range(1, n+1)})
    offs = [(0, 0, 0)]
    for a in range(3):
        for k in f1:
            offs.append(tuple(k if b == a else 0 for b in range(3)))
    for a, b in _PAIRS:
        for p in f1:
            for q in f1:
                o = [0, 0, 0]
                o[a], o[b] = p, q
                offs.append(tuple(o))
    at = {o: s for s, o in enumerate(offs)}
    w1, w2 = np.zeros((3, len(offs))), np.zeros((3, 3, len(offs)))
    for a in range(3):
        w2[a, a, 0] = d0
        for k in f1:
            s = at[tuple(k if b == a else 0 for b in range(3))]
            w1[a, s] = f1[k]
            w2[a, a, s] = d2[abs(k)-1]
    for a, b in _PAIRS:
        for p in f1:
            for q in f1:
                o = [0, 0, 0]
                o[a], o[b] = p, q
                w2[a, b, at[tuple(o)]] = w2[b, a, at[tuple(o)]] = f1[p]*f1[q]
    return np.array(offs, float), w1, w2


def electric_magnetic(sample, points, h, order=6):
    """gamma_ij, E_ij, B_ij at points [N,3] by centred differences of spacing h."""
    points = np.asarray(points, float)
    n = len(points)
    offs, w1, w2 = _stencil(order)
    s = len(offs)
    g, k = sample((points[:, None, :] + h*offs[None]).reshape(-1, 3))
    g = np.asarray(g, float).reshape(n, s, 3, 3)
    k = np.asarray(k, float).reshape(n, s, 3, 3)
    g0, k0 = g[:, 0], k[:, 0]
    # The value at the centre is taken off first: less roundoff, same derivative.
    dg = np.einsum("as,nsij->naij", w1, g - g0[:, None])/h
    dk = np.einsum("as,nsij->naij", w1, k - k0[:, None])/h
    ddg = np.einsum("abs,nsij->nabij", w2, g - g0[:, None])/h**2
    gi = np.linalg.inv(g0)
    # Gamma_lij = 1/2 (d_i g_lj + d_j g_li - d_l g_ij), and its derivative d_m
    low = 0.5*(np.einsum("nilj->nlij", dg) + np.einsum("njli->nlij", dg) - dg)
    dlow = 0.5*(np.einsum("nmilj->nmlij", ddg) + np.einsum("nmjli->nmlij", ddg) - ddg)
    dgi = -np.einsum("nka,nmab,nbl->nmkl", gi, dg, gi)
    gam = np.einsum("nkl,nlij->nkij", gi, low)
    dgam = np.einsum("nmkl,nlij->nmkij", dgi, low) + np.einsum("nkl,nmlij->nmkij", gi, dlow)
    # R_ij = d_k G^k_ij - d_j G^k_ik + G^k_kl G^l_ij - G^k_jl G^l_ik
    ric = (np.einsum("nkkij->nij", dgam) - np.einsum("njkik->nij", dgam)
           + np.einsum("nkkl,nlij->nij", gam, gam) - np.einsum("nkjl,nlik->nij", gam, gam))
    trk = np.einsum("nij,nij->n", gi, k0)
    e = ric + trk[:, None, None]*k0 - np.einsum("nik,nkl,nlj->nij", k0, gi, k0)
    # D_k K_lj; eps_i^{kl} = g_im [mkl]/sqrt(det g)
    dcov = dk - np.einsum("nmkl,nmj->nklj", gam, k0) - np.einsum("nmkj,nlm->nklj", gam, k0)
    b = np.einsum("nim,mkl,nklj->nij", g0, _LC, dcov)/np.sqrt(np.linalg.det(g0))[:, None, None]
    return g0, 0.5*(e + e.transpose(0, 2, 1)), 0.5*(b + b.transpose(0, 2, 1))


def triad(g, x, tetrad_order="phi_r_theta"):
    """Orthonormal e_r, e_theta, e_phi [N,3] at x [N,3] relative to the centre."""
    X, Y, Z = x.T
    rho2 = X*X + Y*Y
    start = {"r": x, "phi": np.stack([-Y, X, 0*X], 1),
             "theta": np.stack([X*Z, Y*Z, -rho2], 1)}
    names = tetrad_order.split("_")
    if sorted(names) != ["phi", "r", "theta"]:
        raise ValueError("tetrad_order must hold r, theta and phi")
    done = {}
    for name in names:
        v = start[name]
        for u in done.values():
            v = v - np.einsum("ni,nij,nj->n", u, g, v)[:, None]*u
        done[name] = v/np.sqrt(np.einsum("ni,nij,nj->n", v, g, v))[:, None]
    return done["r"], done["theta"], done["phi"]


def psi4_points(sample, points, center, h, order=6, tetrad_order="phi_r_theta"):
    """Psi4 (complex, [N]) at points, tetrad centred on `center`."""
    points = np.asarray(points, float)
    g, e, b = electric_magnetic(sample, points, h, order)
    _, th, ph = triad(g, points - np.asarray(center, float), tetrad_order)
    mbar = (th - 1j*ph)/sqrt(2)
    return np.einsum("nij,ni,nj->n", -e + 1j*b, mbar, mbar)


def sylm(l, m, theta, phi, s=-2):
    """Spin-weighted harmonic sY_lm, [A07] eqs. (II.7), (II.8) with s -> -s."""
    s = -s
    c, d = np.cos(theta/2), np.sin(theta/2)
    norm = sqrt(factorial(l+m)*factorial(l-m)*factorial(l+s)*factorial(l-s))
    out = 0.0
    for k in range(max(0, m-s), min(l+m, l-s)+1):
        den = factorial(l+m-k)*factorial(l-s-k)*factorial(k)*factorial(k+s-m)
        out = out + (-1)**k*norm/den*c**(2*l+m-s-2*k)*d**(2*k+s-m)
    return (-1)**s*sqrt((2*l+1)/(4*pi))*out*np.exp(1j*m*phi)


def sphere(n_theta, n_phi):
    """theta, phi, weight (flat arrays): Gauss-Legendre in cos theta, equal in phi."""
    u, w = np.polynomial.legendre.leggauss(n_theta)
    th, ph = np.meshgrid(np.arccos(u), 2*pi*np.arange(n_phi)/n_phi, indexing="ij")
    return th.ravel(), ph.ravel(), np.repeat(w*2*pi/n_phi, n_phi)


def psi4_modes(sample, r, center, h, lmax=4, n_theta=24, n_phi=48,
               order=6, tetrad_order="phi_r_theta"):
    """Modes {(l, m): complex} of Psi4 (not r*Psi4), l = 2..lmax, on the coordinate
    sphere of radius r.  order 6 has 7 stencil points a side, order 4 has 5."""
    th, ph, w = sphere(n_theta, n_phi)
    nrm = np.stack([np.sin(th)*np.cos(ph), np.sin(th)*np.sin(ph), np.cos(th)], 1)
    center = np.asarray(center, float)
    psi = np.concatenate([psi4_points(sample, center + r*p, center, h, order, tetrad_order)
                          for p in np.array_split(nrm, max(1, len(nrm)//256))])
    return {(l, m): complex(np.sum(w*np.conj(sylm(l, m, th, ph))*psi))
            for l in range(2, lmax+1) for m in range(-l, l+1)}


# ---------------------------------------------------------------- block data
FIELDS = ("chi", "gxx", "gxy", "gxz", "gyy", "gyz", "gzz",
          "K", "Axx", "Axy", "Axz", "Ayy", "Ayz", "Azz")
_ODD = ("gxz", "gyz", "Axz", "Ayz")         # odd under z -> -z
_SYM = np.array([[0, 1, 2], [1, 3, 4], [2, 4, 5]])


def _lagrange6(u, n):
    """First index and 6 weights for positions u (in spacings) on nodes 0..n-1."""
    i0 = np.clip(np.floor(u).astype(int) - 2, 0, n - 6)
    t = u - i0
    w = np.ones((len(u), 6))
    for a in range(6):
        for b in range(6):
            if a != b:
                w[:, a] *= (t - b)/(a - b)
    return i0, w


def sample_from_blocks(blocks, mirror=False, fields=FIELDS, margin=0.0):
    """Make sample(points) from blocks (origin xyz of the first point, spacing,
    array [fields, nz, ny, nx]).

    fields: the name of each array component in turn (any name outside FIELDS is
        skipped); the default is the order of FIELDS for the first 14.
    chi is defined by gamma_ij = gt_ij/chi (chi = psi^-4), K_ij = (At_ij + gt_ij K/3)/chi.
    Interpolation: 6-point Lagrange an axis, wholly inside the finest block that
        holds the point (off-centre near its edges; between blocks of equal spacing
        the one where the point lies deepest).
    mirror: fields are given for z >= 0; a point at z < 0 takes the value at |z| with
        xz and yz components of changed sign.  Blocks that start at z = 0 or at half
        a spacing get mirrored layers below, so stencils stay centred there.
    margin: how far (in spacings) outside its first and last points a block may be
        used; 0.5 closes the gap between cell-centred blocks without ghost points,
        at the price of slight extrapolation.
    """
    pick = [list(fields).index(f) for f in FIELDS]
    sign = np.array([-1.0 if f in _ODD else 1.0 for f in FIELDS])
    made = []
    for org, dx, arr in blocks:
        org, dx = np.array(org, float), float(dx)
        # one field at a time: h5py data sets work too
        a = np.stack([np.asarray(arr[p], float) for p in pick])
        if mirror:
            first = org[2]/dx
            if abs(first - round(2*first)/2) < 1e-6 and round(2*first) <= 1:
                # drop layers below the plane, then put three mirrored ones there
                skip = int(np.ceil(-first - 1e-6)) if first < 0 else 0
                a, z0 = a[:, skip:], first + skip          # z0 is 0 or 1/2
                lay = [3, 2, 1] if abs(z0) < 1e-6 else [2, 1, 0]
                a = np.concatenate([a[:, lay]*sign[:, None, None, None], a], 1)
                org[2] = (z0 - 3)*dx
        if min(a.shape[1:]) < 6:
            raise ValueError("a block needs 6 points an axis")
        made.append((org, dx, a))
    made.sort(key=lambda b: b[1])

    def sample(points):
        p = np.array(points, float)
        flip = mirror & (p[:, 2] < 0)
        p[flip, 2] *= -1
        best = np.full(len(p), -1)
        depth, size = np.full(len(p), -np.inf), np.full(len(p), np.inf)
        for ib, (org, dx, a) in enumerate(made):
            u = (p - org)/dx
            last = np.array(a.shape[:0:-1]) - 1
            d = np.minimum(u, last - u).min(1)
            better = (d >= -margin - 1e-9) & ((dx < size*(1 - 1e-9))
                                              | ((dx < size*(1 + 1e-9)) & (d > depth)))
            best[better], depth[better], size[better] = ib, d[better], dx
        if (best < 0).any():
            raise ValueError(f"{(best < 0).sum()} points in no block, first {p[best < 0][0]}")
        q = np.empty((len(p), len(FIELDS)))
        for ib in np.unique(best):
            org, dx, a = made[ib]
            at = np.nonzero(best == ib)[0]
            nz, ny, nx = a.shape[1:]
            flat = a.reshape(len(FIELDS), -1)
            for part in np.array_split(at, len(at)//20000 + 1):
                u = (p[part] - org)/dx
                (i, wx), (j, wy), (k, wz) = (_lagrange6(u[:, c], n)
                                             for c, n in enumerate((nx, ny, nz)))
                o = np.arange(6)
                idx = (((k[:, None]+o)[:, :, None, None]*ny
                        + (j[:, None]+o)[:, None, :, None])*nx
                       + (i[:, None]+o)[:, None, None, :]).reshape(len(part), -1)
                w = np.einsum("na,nb,nc->nabc", wz, wy, wx).reshape(len(part), -1)
                for f in range(len(FIELDS)):
                    q[part, f] = np.einsum("ns,ns->n", flat[f][idx], w)
        q[flip] *= sign
        chi = q[:, 0, None, None]
        gt, at_ = q[:, 1:7][:, _SYM], q[:, 8:14][:, _SYM]
        return gt/chi, (at_ + gt*q[:, 7, None, None]/3)/chi

    return sample
