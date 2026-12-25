"""Tests of psi4.py.  Run: nice -n 19 python -B check_psi4.py

CRITERIA, written before the first run (changes, if any, are listed below them)
 0  harmonics: equal to the printed l = 2 list of Ajith et al. (II.9)-(II.13) and
    orthonormal on the quadrature sphere for l <= 4, both to 1e-12.
 1a flat space, Cartesian: all |modes| < 1e-12.
 1b flat space in curved coordinates (gamma = J^T J, K = 0): modes -> 0 at observed
    order >= 5.5 (order=6) and >= 3.5 (order=4) when h is halved.
 1c Schwarzschild, isotropic, centred, M = 1, r = 5: the same orders.
 2a wave l = 2, m = 0 and m = 2 (rotating), r = 10, several times, against the exact
    linearised Psi4 at that r: error / largest amplitude < 1e-3 at h = 0.2 and < 1e-5
    at h = 0.1; order >= 5.5; every other mode below the same bounds.
 2b large r: r*Psi4 against r*(h_plus'' - i h_cross'') leading part, sqrt6 r C'':
    difference < 5 % at r = 200 and halved (ratio 1.8 to 2.2) at r = 400.
 2c the same wave ingoing: agrees with the exact (small) Psi4 to 1e-3 of the
    outgoing amplitude at h = 0.2.
 3  m = 0 wave turned from z to x: (2,0) -> -1/2, (2,+-2) -> +sqrt(3/8),
    (2,+-1) -> 0 of the unturned mode, each to 1e-3 of it.
 4a mirror: fields at z < 0 from half blocks equal those from full blocks to 1e-12,
    for first points at z = 0 and at half a spacing, with and without ghost layers.
 4b waves on two levels of blocks with a mirror, r = 6: modes equal those of the
    analytic sample to 1e-3 of the amplitude, and the difference falls by > 16
    when the grid spacing is halved (h kept).
 5  (added to the request) strong field off centre: Kerr-Schild hole, at rest and with
    boost v = 0.5: tr E = 0, E.E - B.B = 6 M^2/R^6, E.B = 0 to 1e-5 of 6 M^2/R^6
    (tr E: of its root) at h = 0.05; order >= 5.5; B not small in the boosted case.
CHANGES AFTER THE FIRST RUN: none.

The wave: Teukolsky's (Phys. Rev. D 26, 745, 1982) even-parity quadrupole in the form
of Rinne, arXiv:0809.1761, eq. (4), (11) and the l = 2 list of his Appendix A,
argument x = r - t outgoing, r + t ingoing, here with the normalised Y_2m.  h_ij is TT
with lapse 1 and shift 0, so K_ij = -1/2 dh_ij/dt.
Exact linearised Psi4 (derived here): E_ij = -1/2 h_ij'', B = curl K.  With Rinne's
(10), h(mbar,mbar) = sqrt6 C -2Y and h(r,mbar) = sqrt3 B -1Y, and
(curl T)(mbar,mbar) = i [D_mbar T(r,mbar) - D_r T(mbar,mbar)], so
   Psi4_2m = sqrt6/2 [ C_tt + (B_t - C_t)/r - C_tr ],
which tends to sqrt6 C_tt = h_plus'' - i h_cross'' for an outgoing wave.
The metric is the real part of a complex F times Y_2m: mode m gets half of that,
mode -m the conjugate half ((-1)^m = 1), and m = 0 the real part.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "4"
import sys
import time
import numpy as np
from psi4 import (FIELDS, electric_magnetic, psi4_modes, sample_from_blocks, sphere, sylm)

T0, FAILED = time.time(), []


def check(name, ok, text):
    print(f"{'pass' if ok else 'FAIL'}  {name:5s} {text}", flush=True)
    if not ok:
        FAILED.append(name)


def biggest(modes, skip=()):
    return max(abs(v) for k, v in modes.items() if k not in skip)


# ------------------------------------------------------------------ the wave
# {(order of derivative of F, power of 1/r): coefficient}
RAD = {"A": {(2, 3): -24, (1, 4): 72, (0, 5): -72},
       "B": {(3, 2): -4, (2, 3): 12, (1, 4): -24, (0, 5): 24},
       "C": {(4, 1): -2, (3, 2): 4, (2, 3): -6, (1, 4): 6, (0, 5): -6}}


def d_r(c):
    out = {}
    for (n, p), v in c.items():
        out[n+1, p] = out.get((n+1, p), 0) + v
        out[n, p+1] = out.get((n, p+1), 0) - p*v
    return out


def d_t(c, sig):
    return {(n+1, p): sig*v for (n, p), v in c.items()}


class Wave:
    """F(x) = amp exp(-(x/w)^2 + i om x), x = r + sig*t (sig = -1 outgoing)."""

    def __init__(self, m, amp=1.0, w=2.0, om=0.0, sig=-1):
        self.m, self.amp, self.w, self.om, self.sig = m, amp, w, om, sig

    def rad(self, c, r, t):
        x = np.asarray(r + self.sig*t, float)
        p, q = -2*x/self.w**2 + 1j*self.om, -2/self.w**2
        f = [self.amp*np.exp(-(x/self.w)**2 + 1j*self.om*x)]
        f.append(p*f[0])
        for n in range(1, 7):
            f.append(p*f[n] + n*q*f[n-1])
        return sum(v*f[n]/r**k for (n, k), v in c.items())

    def psi(self, r, t):
        """Exact linearised modes {m: value}."""
        s, C = self.sig, RAD["C"]
        ct = d_t(C, s)
        z = np.sqrt(6)/2*(self.rad(d_t(ct, s), r, t) - self.rad(d_r(ct), r, t)
                          + (self.rad(d_t(RAD["B"], s), r, t) - self.rad(ct, r, t))/r)
        return {0: complex(z.real)} if self.m == 0 else {self.m: z/2, -self.m: np.conj(z)/2}

    def far(self, r, t):
        z = np.sqrt(6)*self.rad({(6, 1): -2}, r, t)
        return {0: complex(z.real)} if self.m == 0 else {self.m: z/2, -self.m: np.conj(z)/2}

    def sample(self, t):
        def f(p):
            x, y, z = p.T
            r = np.sqrt((p*p).sum(1))
            rho = np.sqrt(x*x + y*y)
            c, s = z/r, rho/r
            safe = np.where(rho > 0, rho, 1)
            cp, sp = np.where(rho > 0, x/safe, 1), y/safe
            if self.m == 0:
                n = np.sqrt(5/(16*np.pi))
                Y, Yt, Yp, Ytt, Ytp = n*(2-3*s*s), -6*n*c*s, 0*s, 3*n*s*s, 0*s
            else:
                n = np.sqrt(15/(32*np.pi))*(cp + 1j*sp)**2
                Y, Yt, Yp, Ytt, Ytp = n*s*s, 2*n*c*s, 2j*n*s, n*(1+c*c), 2j*n*c
            er = np.stack([s*cp, s*sp, c], 1)
            et = np.stack([c*cp, c*sp, -s], 1)
            ep = np.stack([-sp, cp, 0*c], 1)
            out = []
            for dt in (False, True):
                A, B, C = (self.rad(d_t(RAD[k], self.sig) if dt else RAD[k], r, t) for k in "ABC")
                comp = [(er, er, A*Y), (er, et, B*Yt), (er, ep, B*Yp), (et, et, -A*Y/2 + C*Ytt),
                        (et, ep, C*Ytp), (ep, ep, -A*Y/2 - C*Ytt)]
                h = 0
                for a, b, v in comp:
                    ab = np.einsum("ni,nj,n->nij", a, b, v.real)
                    h = h + (ab if a is b else ab + ab.transpose(0, 2, 1))
                out.append(h)
            return np.eye(3) + out[0], -0.5*out[1]
        return f

    def normalised(self, r, peak=1e-6):
        ts = np.linspace(r-6, r+6, 241)
        top = max(max(abs(v) for v in self.psi(r, t).values()) for t in ts)
        self.amp *= peak/top
        return self


PEAK = 1e-6
ORIGIN = (0.0, 0.0, 0.0)

# ------------------------------------------------------------------ 0
th, ph, wt = sphere(24, 48)
c = np.cos(th)
listed = {2: np.sqrt(5/(64*np.pi))*(1+c)**2, 1: np.sqrt(5/(16*np.pi))*np.sin(th)*(1+c),
          0: np.sqrt(15/(32*np.pi))*np.sin(th)**2, -1: np.sqrt(5/(16*np.pi))*np.sin(th)*(1-c),
          -2: np.sqrt(5/(64*np.pi))*(1-c)**2}
e1 = max(np.abs(sylm(2, m, th, ph) - v*np.exp(1j*m*ph)).max() for m, v in listed.items())
Yall = np.array([sylm(l, m, th, ph) for l in range(2, 5) for m in range(-l, l+1)])
e2 = np.abs((Yall.conj()*wt) @ Yall.T - np.eye(len(Yall))).max()
check("0", max(e1, e2) < 1e-12, f"harmonics: list {e1:.1e}, orthonormal {e2:.1e}")


# ------------------------------------------------------------------ 1
def flat(p):
    return np.broadcast_to(np.eye(3), (len(p), 3, 3)), np.zeros((len(p), 3, 3))


def flat_curved(p):
    x, y, z = p.T                  # X = x + a sin(y+z/2), Y = y + a cos(x-z), Z = z + a sin(x+y)
    a, o = 0.1, np.ones(len(p))
    u, v, w = a*np.cos(y+z/2), a*np.sin(x-z), a*np.cos(x+y)
    J = np.array([[o, u, u/2], [-v, o, v], [w, w, o]]).transpose(2, 0, 1)
    return np.einsum("nki,nkj->nij", J, J), np.zeros((len(p), 3, 3))


def schwarzschild(p):
    psi = 1 + 0.5/np.sqrt((p*p).sum(1))
    return psi[:, None, None]**4*np.eye(3), np.zeros((len(p), 3, 3))


v = biggest(psi4_modes(flat, 5.0, ORIGIN, 0.1))
check("1a", v < 1e-12, f"flat: largest mode {v:.1e}")
for name, f, hs in (("1b", flat_curved, (0.4, 0.2)), ("1c", schwarzschild, (0.8, 0.4))):
    for order, need in ((6, 5.5), (4, 3.5)):
        a, b = (biggest(psi4_modes(f, 5.0, ORIGIN, h, order=order)) for h in hs)
        o = np.log2(a/b)
        check(name, o >= need, f"{f.__name__}, order {order}: largest mode {a:.2e} (h={hs[0]}), "
              f"{b:.2e} (h={hs[1]}), observed order {o:.2f}")

# ------------------------------------------------------------------ 2
R = 10.0
TIMES = (R-1.6, R-0.4, R+0.9)
waves = {0: Wave(0).normalised(R, PEAK), 2: Wave(2, om=0.7).normalised(R, PEAK)}
keep = {}
for m, wv in waves.items():
    errs, other = {}, {}
    for h in (0.4, 0.2, 0.1):
        errs[h] = other[h] = 0.0
        for t in TIMES:
            got, ex = psi4_modes(wv.sample(t), R, ORIGIN, h), wv.psi(R, t)
            errs[h] = max(errs[h], max(abs(got[2, k] - x) for k, x in ex.items())/PEAK)
            other[h] = max(other[h], biggest(got, [(2, k) for k in ex])/PEAK)
            if h == 0.2:
                keep[m, t] = got
    o = np.log2(errs[0.4]/errs[0.2])
    ok = (max(errs[0.2], other[0.2]) < 1e-3 and max(errs[0.1], other[0.1]) < 1e-5 and o >= 5.5)
    check("2a", ok, f"m={m}: error " + ", ".join(f"{errs[h]:.2e}" for h in errs)
          + f" at h=0.4, 0.2, 0.1; order {o:.2f}; other modes " + ", ".join(f"{other[h]:.1e}" for h in other))
    for t in TIMES:
        print(f"        t={t:5.1f}  " + "  ".join(
            f"(2,{k:+d}) got {keep[m, t][2, k]/PEAK:+.5f} exact {x/PEAK:+.5f}" for k, x in wv.psi(R, t).items()))
for m in (0, 2):
    d = []
    for r in (200.0, 400.0):
        wv = Wave(m, om=0.7*(m > 0)).normalised(r, PEAK)
        dd = 0.0
        for s in (-1.6, -0.4, 0.9):
            got, far = psi4_modes(wv.sample(r+s), r, ORIGIN, 0.2), wv.far(r, r+s)
            dd = max(dd, max(abs(got[2, k] - x) for k, x in far.items())/PEAK)
        d.append(dd)
    check("2b", d[0] < 0.05 and 1.8 < d[0]/d[1] < 2.2,
          f"m={m}: from the far-zone formula by {d[0]:.2e} (r=200), {d[1]:.2e} (r=400), ratio {d[0]/d[1]:.2f}")
for m, wv in waves.items():
    win = Wave(m, amp=wv.amp, om=wv.om, sig=+1)
    e, top = 0.0, 0.0
    for s in (-1.6, -0.4, 0.9):
        got, ex = psi4_modes(win.sample(-R+s), R, ORIGIN, 0.2), win.psi(R, -R+s)
        e = max(e, max(abs(got[2, k] - x) for k, x in ex.items())/PEAK)
        top = max(top, max(abs(x) for x in ex.values())/PEAK)
    check("2c", e < 1e-3, f"m={m} ingoing: error {e:.2e}, exact size {top:.2e} of the outgoing amplitude")

# ------------------------------------------------------------------ 3
ROT = np.array([[0., 0, 1], [0, 1, 0], [-1, 0, 0]])          # takes z to x


def turned(f):
    def g(p):
        return tuple(np.einsum("ai,nij,bj->nab", ROT, q, ROT) for q in f(p @ ROT))
    return g


t = TIMES[1]
got, one = psi4_modes(turned(waves[0].sample(t)), R, ORIGIN, 0.2), keep[0, t][2, 0]
ratio = {m: got[2, m]/one for m in range(-2, 3)}
want = {-2: np.sqrt(3/8), -1: 0, 0: -0.5, 1: 0, 2: np.sqrt(3/8)}
e = max(abs(ratio[m] - want[m]) for m in want)
check("3", e < 1e-3, f"turned to x: largest error {e:.1e}; ratios "
      + ", ".join(f"m={m:+d} {ratio[m].real:+.6f}{ratio[m].imag:+.0e}i" for m in ratio))


# ------------------------------------------------------------------ 4
def make_block(f, lo, dx, n):
    """A block of n = (nx, ny, nz) points with first point lo, single source f."""
    ax = [lo[i] + dx*np.arange(n[i]) for i in range(3)]
    Z, Y, X = np.meshgrid(ax[2], ax[1], ax[0], indexing="ij")
    p = np.stack([X.ravel(), Y.ravel(), Z.ravel()], 1)
    out = np.empty((len(FIELDS), len(p)))
    for part in np.array_split(np.arange(len(p)), len(p)//100000 + 1):
        g, k = f(p[part])
        chi = np.linalg.det(g)**(-1/3)
        gt = g*chi[:, None, None]
        tr = np.einsum("nij,nij->n", np.linalg.inv(g), k)
        at = k*chi[:, None, None] - gt*tr[:, None, None]/3
        row = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)]
        out[:, part] = [chi, *(gt[:, i, j] for i, j in row), tr, *(at[:, i, j] for i, j in row)]
    return np.array(lo, float), dx, out.reshape(len(FIELDS), n[2], n[1], n[0])


big = Wave(2, om=0.7).normalised(3.0, 1e-2).sample(3.5)       # large, only to test the bookkeeping
rng = np.random.default_rng(1)
pts = rng.uniform((-1, 1, -1), (1, 3, 1), (4000, 3))
worst = 0.0
for shift in (0.0, 0.5):
    d = 0.1
    full = sample_from_blocks([make_block(big, (-1.5, 0.5, (shift-16)*d), d, (31, 31, 33 - int(2*shift)))])(pts)
    for ghosts in (0, 3):
        half = sample_from_blocks([make_block(big, (-1.5, 0.5, (shift-ghosts)*d), d, (31, 31, 17+ghosts))],
                                  mirror=True)(pts)
        worst = max(worst, *(np.abs(a-b).max() for a, b in zip(full, half)))
odd = np.abs(full[0][:, 0, 2]).max()
check("4a", worst < 1e-12, f"mirror against full blocks: {worst:.1e} (gamma_xz reaches {odd:.1e})")

R4 = 6.0
for m in (0, 2):
    wv = Wave(m, om=0.7*(m > 0)).normalised(R4, PEAK)
    f = wv.sample(R4 - 0.4)
    direct = psi4_modes(f, R4, ORIGIN, 0.2)
    ds = []
    for d in (0.2, 0.1):
        L = 7.2
        n = int(round(L/d))
        # cell-centred: coarse everywhere, fine (half the spacing) for x > 0 in two overlapping blocks
        coarse = make_block(f, (-L+d/2, -L+d/2, d/2), d, (2*n, 2*n, n))
        fd = d/2
        k = int(round(2.4/fd))
        fine = [make_block(f, (3.0+fd/2, y+fd/2, fd/2), fd, (int(round(4.2/fd)), k+8, k))
                for y in (-2.4, 0.0)]
        s = sample_from_blocks([coarse] + fine, mirror=True)
        got = psi4_modes(s, R4, ORIGIN, 0.2)
        ds.append(max(abs(got[q] - direct[q]) for q in got)/PEAK)
    ex = wv.psi(R4, R4-0.4)
    e = max(abs(got[2, q] - x) for q, x in ex.items())/PEAK
    check("4b", ds[0] < 1e-3 and ds[0]/ds[1] > 16, f"m={m}: blocks against analytic sample {ds[0]:.2e} "
          f"(0.2 and 0.1), {ds[1]:.2e} (0.1 and 0.05), ratio {ds[0]/ds[1]:.0f}; against exact {e:.2e}")


# ------------------------------------------------------------------ 5
def kerr_schild(v):
    """gamma_ij, K_ij of a Kerr-Schild Schwarzschild hole, M = 1, boost v along x, t = 0.
    First derivatives by complex step (exact to roundoff)."""
    G = 1/np.sqrt(1 - v*v)

    def metric(X):
        t, x, y, z = X
        xx = G*(x - v*t)
        rr = np.sqrt(xx*xx + y*y + z*z)
        lt, lx = 1.0, xx/rr
        el = [G*(lt - v*lx), G*(lx - v*lt), y/rr, z/rr]
        return np.array([[2/rr*el[a]*el[b] + (a == b)*(-1 if a == 0 else 1)
                          for b in range(4)] for a in range(4)])

    def f(p):
        X = [np.zeros(len(p), complex)] + [p[:, i].astype(complex) for i in range(3)]
        g4 = metric(X).real
        dg = np.empty((4, 4, 4, len(p)))
        for a in range(4):
            Y = list(X)
            Y[a] = X[a] + 1e-30j
            dg[a] = metric(Y).imag/1e-30
        g = g4[1:, 1:].transpose(2, 0, 1)
        low = 0.5*(np.einsum("iljn->nlij", dg[1:, 1:, 1:]) + np.einsum("jlin->nlij", dg[1:, 1:, 1:])
                   - np.einsum("lijn->nlij", dg[1:, 1:, 1:]))
        bl = g4[0, 1:].T
        bu = np.linalg.solve(g, bl[..., None])[..., 0]
        alpha = np.sqrt(np.einsum("ni,ni->n", bl, bu) - g4[0, 0])
        db = dg[1:, 0, 1:].transpose(2, 0, 1)
        k = db + db.transpose(0, 2, 1) - 2*np.einsum("nl,nlij->nij", bu, low) - dg[0, 1:, 1:].transpose(2, 0, 1)
        return g, k/(2*alpha[:, None, None])
    return f


pts = np.array([[4, 1, 2], [-3, 2, 3], [1, -5, 1], [2, 2, -4], [-4, -2, -2.]])
for v in (0.0, 0.5):
    R2 = pts[:, 0]**2/(1 - v*v) + pts[:, 1]**2 + pts[:, 2]**2
    inv = 6/R2**3
    res = []
    for h in (0.2, 0.1, 0.05):
        g, E, B = electric_magnetic(kerr_schild(v), pts, h)
        gi = np.linalg.inv(g)
        dot = lambda a, b: np.einsum("nij,nia,njb,nab->n", a, gi, gi, b)
        res.append(max(np.abs(np.einsum("nij,nij->n", gi, E)/np.sqrt(inv)).max(),
                       np.abs((dot(E, E) - dot(B, B))/inv - 1).max(), np.abs(dot(E, B)/inv).max()))
    size = (dot(B, B)/inv).max()
    o = np.log2(res[0]/res[1])
    check("5", res[2] < 1e-5 and o >= 5.5 and (v == 0 or size > 0.05),
          f"Kerr-Schild v={v}: error {res[0]:.1e}, {res[1]:.1e}, {res[2]:.1e} at h=0.2, 0.1, 0.05; "
          f"order {o:.2f}; B.B up to {size:.2f} of 6M^2/R^6")

print(f"{'ALL PASSED' if not FAILED else 'FAILED: ' + ' '.join(FAILED)} in {time.time()-T0:.0f} s")
sys.exit(bool(FAILED))
