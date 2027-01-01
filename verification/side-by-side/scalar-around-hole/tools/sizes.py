"""Sizes for ../SCALAR_LISTS.md, from the exact stationary scalar field on Kerr-Schild slices: sizes.py > ../results/spin06/sizes.txt     (numpy, scipy; a quarter of an hour)
No evolution and no part of either program: the exact field and metric are put on the grid's points, the stencils of the programs' formulas are applied, and what is left over is carried to the average on the horizon.
Field: Sigma box(phi) = d_r(Delta d_r phi) + angular part = - W(r) Sigma G, by modes P_l(cos theta), regular at the horizon and continued inwards to the cut-out; W is the switch-off. In units of lambda/M^2.
Carrying: the area element of Kerr's horizon is (r_+^2 + a^2) sin(theta), so the average sees l = 0 only, and a left-over tau gives
  change of the average = 1/(4 pi) int_(outside) tau ln((r - r_-)/(r - r_+))/(r_+ - r_-) d^3x     (det g = -1 in these coordinates).
This is the first order of a settled state, on the exact metric; what the points inside the horizon do to it is NOT in it."""
import numpy as np
from scipy.interpolate import make_interp_spline
from scipy.special import eval_legendre
from numpy.polynomial.legendre import leggauss

LS = range(0, 15, 2)
C, WC = leggauss(60)
S3 = [(0, 0), (0, 1), (0, 2), (0, 3), (1, 1), (1, 2), (1, 3), (2, 2), (2, 3), (3, 3)]


def switch(r, z):
    if z is None: return np.ones_like(r)
    s = np.clip((r - z[0]) / (z[1] - z[0]), 0, 1); return s**3 * (10 - 15 * s + 6 * s * s)


class Field:
    def __init__(f, a, zone):
        f.a, f.zone = a, zone; f.b = np.sqrt(1 - a * a); f.rp, f.rm = 1 + f.b, 1 - f.b; f.modes = {}
        ls = np.array(list(LS)); D = lambda r: r * r - 2 * r + a * a; k = ls * (ls + 1.0); Dp = 2 * f.b; d = 1e-3
        pl = np.stack([(2 * l + 1) / 2 * eval_legendre(l, C) * WC for l in ls])
        def source(r): r = np.atleast_1d(r); return pl @ (48 * np.real((r[:, None] - 1j * a * C) ** -6.0) * (r[:, None] ** 2 + a * a * C**2)).T * switch(r, zone)
        P = lambda r: np.stack([eval_legendre(l, (r - 1) / f.b) for l in ls])
        def rk4(rate, y, dx, n):                                  # rate(i, y): i counts half steps
            out = [y]
            for i in range(0, 2 * n, 2):
                k1 = rate(i, y); k2 = rate(i + 1, y + dx / 2 * k1); k3 = rate(i + 1, y + dx / 2 * k2); k4 = rate(i + 2, y + dx * k3); y = y + dx / 6 * (k1 + 2 * k2 + 2 * k3 + k4); out.append(y)
            return np.stack(out)
        # outside, in ln(r - r_+): phi = P u, u' = -I/(Delta P^2), I = int P S
        s0 = source(f.rp)[:, 0]; n, R = 8000, 4000.0; t = np.linspace(np.log(d), np.log(R - f.rp), 2 * n + 1); r = f.rp + np.exp(t); S, Pr, J = source(r), P(r), np.exp(t); De = D(r)
        y = rk4(lambda i, y: np.stack([Pr[:, i] * S[:, i], -y[0] / (De[i] * Pr[:, i] ** 2)]) * J[i], np.stack([source(f.rp + d / 2)[:, 0] * d * P(np.array([f.rp + d / 2]))[:, 0], 0 * s0]), t[2] - t[0], n)
        u = y[:, 1] - y[-1, 1]; u[:, 0] += y[-1, 0, 0] * np.log((R - f.rm) / (R - f.rp)) / (2 * f.b); rs = r[::2]; out = u * Pr[:, ::2].T
        # the value at the horizon from the series, then inwards
        s1 = (source(f.rp + 1e-4) - source(f.rp - 1e-4))[:, 0] / 2e-4; ser = lambda p0, x: p0 + (k * p0 - s0) / Dp * x + ((k - 2) * (k * p0 - s0) / Dp - s1) / (2 * Dp) * x * x / 2
        p0 = (out[0] - ser(0 * k, d)) / (ser(0 * k + 1, d) - ser(0 * k, d)); p1 = (k * p0 - s0) / Dp; p2 = ((k - 2) * p1 - s1) / (2 * Dp); n = 4000
        ri = np.linspace(f.rp - d, 0.62, 2 * n + 1); Si, Di = source(ri), D(ri)
        y = rk4(lambda i, y: np.stack([y[1], (k * y[0] - Si[:, i] - (2 * ri[i] - 2) * y[1]) / Di[i]]), np.stack([ser(p0, -d), p1 - p2 * d]), ri[2] - ri[0], n)
        rr = np.concatenate([ri[::-2], [f.rp], rs]); val = np.concatenate([y[::-1, 0], [p0], out])
        for m, l in enumerate(ls): f.modes[l] = (p0[m], make_interp_spline(rr, val[:, m], k=5))
    def at(f, r, c): return sum(m[1](np.maximum(r, 0.62)) * eval_legendre(l, c) for l, m in f.modes.items())


def ks_r(a, x):
    R2 = (x * x).sum(0) - a * a; return np.sqrt(0.5 * (R2 + np.sqrt(R2 * R2 + 4 * a * a * x[2] ** 2)))


def metric(a, x):
    r = ks_r(a, x); H2 = 2 * r**3 / (r**4 + a * a * x[2] ** 2); q = r * r + a * a
    l = np.stack([np.ones_like(r), (r * x[0] + a * x[1]) / q, (r * x[1] - a * x[0]) / q, x[2] / r]); g = H2 * l[:, None] * l[None]
    for i, e in enumerate((-1, 1, 1, 1)): g[i, i] += e
    return g


def inverse(g): return np.moveaxis(np.linalg.inv(np.moveaxis(g, (0, 1), (-2, -1))), (-2, -1), (0, 1))


D1 = {-2: 1 / 12, -1: -8 / 12, 1: 8 / 12, 2: -1 / 12}
D2 = {-2: -1 / 12, -1: 16 / 12, 0: -30 / 12, 1: 16 / 12, 2: -1 / 12}
D6 = {-3: 1, -2: -6, -1: 15, 0: -20, 1: 15, 2: -6, 3: 1}


class Level:
    """values at the points of one level; with an edge (half-width E), its outermost three points come from the next coarser level's by 4-point interpolation"""
    def __init__(s, fld, h, edge): s.f, s.h, s.edge = fld, h, edge
    def exact(s, x): r = ks_r(s.f.a, x); return metric(s.f.a, x), s.f.at(r, x[2] / r)
    def __call__(s, x):
        g, p = s.exact(x)
        if s.edge is None: return g, p
        m = np.abs(x).max(0) > s.edge - 2.5 * s.h
        if m.any():
            y = x[:, m]; G, P = 0.0, 0.0; odd = np.rint(y / s.h).astype(int) % 2 == 1
            for i in range(4):
                for j in range(4):
                    for k in range(4):
                        w = np.ones(y.shape[1]); z = y.copy()
                        for ax, n in enumerate((i, j, k)):
                            w *= np.where(odd[ax], (-1 / 16, 9 / 16, 9 / 16, -1 / 16)[n], 1.0 if n == 0 else 0.0); z[ax] += np.where(odd[ax], (2 * n - 3) * s.h, 0)
                        t = w != 0
                        if t.any():
                            gg, pp = s.exact(z[:, t]); A = np.zeros((4, 4, len(w))); B = np.zeros(len(w)); A[:, :, t] = gg * w[t]; B[t] = pp * w[t]; G = G + A; P = P + B
            g[:, :, m] = G; p[m] = P
        return g, p


def box_and_gb(v, x, h):
    """box(phi) and the Gauss-Bonnet term from fourth-order centred differences of g_ab and phi, all time derivatives zero; also g^ab"""
    n = x.shape[1]; e = np.eye(3)[:, :, None] * h; g, p = v(x); gi = inverse(g)
    dg = np.zeros((4, 4, 4, n)); dp = np.zeros((4, n)); dd = np.zeros((4, 4, 4, 4, n)); d2p = np.zeros((4, 4, n))      # dg[c]: d_c g_ab
    for i in range(3):
        for o, w in D2.items():
            G, P = v(x + o * e[i]) if o else (g, p); dd[i + 1, i + 1] += w / h**2 * G; d2p[i + 1, i + 1] += w / h**2 * P
            if o: dg[i + 1] += D1[o] / h * G; dp[i + 1] += D1[o] / h * P
        for j in range(i):
            for o, w in D1.items():
                for q, u in D1.items(): G, P = v(x + o * e[i] + q * e[j]); dd[i + 1, j + 1] += w * u / h**2 * G; d2p[i + 1, j + 1] += w * u / h**2 * P
            dd[j + 1, i + 1] = dd[i + 1, j + 1]; d2p[j + 1, i + 1] = d2p[i + 1, j + 1]
    low = 0.5 * (np.einsum("bcan->abcn", dg) + np.einsum("cban->abcn", dg) - np.einsum("abcn->abcn", dg))               # Gamma_a,bc
    up = np.einsum("adn,dbcn->abcn", gi, low)
    box = np.einsum("abn,abn->n", gi, d2p) - np.einsum("abn,cabn,cn->n", gi, up, dp)
    R = 0.5 * (np.einsum("bcadn->abcdn", dd) + np.einsum("adbcn->abcdn", dd) - np.einsum("acbdn->abcdn", dd) - np.einsum("bdacn->abcdn", dd))
    R += np.einsum("eadn,ebcn->abcdn", low, up) - np.einsum("eacn,ebdn->abcdn", low, up)
    U = np.einsum("aen,ebcdn->abcdn", gi, R); ric = np.einsum("abadn->bdn", U); sc = np.einsum("bdn,bdn->n", gi, ric)
    V = np.einsum("bfn,abcdn->afcdn", gi, U); V = np.einsum("cgn,afcdn->afgdn", gi, V); V = np.einsum("dhn,afgdn->afghn", gi, V)
    Ru = np.einsum("acn,bdn,cdn->abn", gi, gi, ric)
    return box, np.einsum("abcdn,abcdn->n", R, V) - 4 * np.einsum("abn,abn->n", ric, Ru) + sc**2, gi, np.einsum("abn,cabn->cn", gi, up)


def sixth(F, ax): return sum(w * np.roll(F, -o, ax) for o, w in D6.items())


def left_over(fld, h0, diss=0.5, levels=5, sub=6, edges=True):
    """the four left-overs, each carried to the average; and the plain integral over the shells inside the horizon"""
    a = fld.a; tot = np.zeros(5); ins = np.zeros((3, 4)); near = 0.0
    for k in range(levels):
        h = h0 * 2**k; E = 3.2 * 2**k; n = int(round(E / h)); i = np.arange(n + 1); X = np.stack(np.meshgrid(i[1:], i, i, indexing="ij")).reshape(3, -1)
        w = np.where(X[2] > 0, 2, 1) * 4.0; x = X * h * 1.0; top = np.abs(x).max(0); keep = top < E - 2.5 * h       # a quarter turn about z and the mirror in z
        if k: keep &= top > E / 2 - 2.5 * h / 2 + 1e-9
        r = ks_r(a, x); keep &= (r > fld.rp - 0.36) ; x, w, r = x[:, keep], w[keep], r[keep]
        s = (np.arange(sub) + 0.5) / sub - 0.5; ker = np.zeros(len(r))
        for p in s:
            for q in s:
                for t in s: rr = ks_r(a, x + np.array([[p], [q], [t]]) * h); o = rr > fld.rp; ker[o] += np.log((rr[o] - fld.rm) / (rr[o] - fld.rp)) / (fld.rp - fld.rm) / sub**3
        # phi on the points of the level, for the sixth differences; the dissipation's p = d_t phi = -D phi (then d_t phi + D phi = 0); D p is of order h^10 and left out
        q = np.arange(-6, n + 7); Y = np.stack(np.meshgrid(q, q, q, indexing="ij")).reshape(3, -1) * h; ok = ks_r(a, Y) > 0.63; F = np.zeros(Y.shape[1]); T = np.zeros((4, 4, Y.shape[1])); T[:, :, ok], F[ok] = Level(fld, h, E if edges else None)(Y[:, ok]); flat, m = F, n + 13
        v = lambda y: (lambda i: (T[:, :, i], flat[i]))(((np.rint(y / h).astype(int) + 6) * np.array([[m * m], [m], [1]])).sum(0))
        F = F.reshape(3 * (n + 13,)); six = np.stack([sixth(F, m) for m in range(3)]); pt = -diss / (64 * h) * six.sum(0); dpt = np.stack([sum(u / h * np.roll(pt, -o, m) for o, u in D1.items()) for m in range(3)])
        at = tuple(np.rint(x / h).astype(int) + 6); six, pt, dpt = six[(slice(None),) + at], pt[at], dpt[(slice(None),) + at]
        for c in np.array_split(np.arange(len(r)), max(1, len(r) // 3000)):
            y = x[:, c]; box, gb, gi, con = box_and_gb(v, y, h); Wz = switch(r[c], fld.zone); z = y[2] / r[c]
            true = 48 * np.real((r[c] - 1j * a * z) ** -6.0)
            be = gi[0, 1:] / -gi[0, 0]; shift = -gi[0, 0] * (be**2 * six[:, c]).sum(0) / (12 * h * h); ko = 2 * (gi[0, 1:] * dpt[:, c]).sum(0) - con[0] * pt[c]
            parts = np.stack([box + Wz * true, Wz * (gb - true), shift, ko]); mm = w[c] * h**3 / (4 * np.pi)
            t = (parts * mm * ker[c]).sum(1); tot[:4] += t; tot[4] += t.sum(); near += (parts.sum(0) * mm * ker[c])[r[c] < fld.rp + 3 * h].sum()
            for j in range(3):
                sh = (r[c] < fld.rp - 0.1 * j) & (r[c] >= fld.rp - 0.1 * (j + 1)); ins[j] += (parts * mm)[:, sh].sum(1)
    return tot, ins, near


def reading(fld, h, exact_surface=True, nth=24):
    """Roemer's reading on the exact state: 4-point interpolation on the finest level at 24 x 48 Gauss points, area element from interpolated gamma_ij; the surface exact or cut at l = 6"""
    mu, w = leggauss(nth); a, rp = fld.a, fld.rp; R = lambda c: rp * np.sqrt((rp**2 + a * a) / (rp**2 + a * a * c * c))
    if not exact_surface:
        co = [(2 * l + 1) / 2 * (R(C) * eval_legendre(l, C)) @ WC for l in range(0, 7, 2)]; R0 = R; R = lambda c: sum(q * eval_legendre(l, c) for l, q in zip(range(0, 7, 2), co))
    T, F = np.meshgrid(np.arccos(mu), np.arange(2 * nth) * np.pi / nth, indexing="ij"); W = (np.repeat(w[:, None], 2 * nth, 1) / np.sin(T)).ravel(); T, F = T.ravel(), F.ravel()
    X = lambda t, f: R(np.cos(t)) * np.stack([np.sin(t) * np.cos(f), np.sin(t) * np.sin(f), np.cos(t)]); x = X(T, F); E = 1e-4; et = (X(T + E, F) - X(T - E, F)) / 2 / E; ep = (X(T, F + E) - X(T, F - E)) / 2 / E
    if h is None: r = ks_r(a, x); p, g = fld.at(r, x[2] / r), metric(a, x)[1:, 1:]
    else:
        i0 = np.floor(x / h); t = x / h - i0; L = np.stack([-t * (t - 1) * (t - 2) / 6, (t + 1) * (t - 1) * (t - 2) / 2, -(t + 1) * t * (t - 2) / 2, (t + 1) * t * (t - 1) / 6]); p, g = 0.0, 0.0
        for i in range(4):
            for j in range(4):
                for k in range(4):
                    y = (i0 + np.array([[i - 1], [j - 1], [k - 1]])) * h; r = ks_r(a, y); q = L[i, 0] * L[j, 1] * L[k, 2]; p = p + q * fld.at(r, y[2] / np.maximum(r, 1e-9)); g = g + q * metric(a, y)[1:, 1:]
    q = lambda u, v: np.einsum("ijn,in,jn->n", g, u, v); dA = np.sqrt(q(et, et) * q(ep, ep) - q(et, ep) ** 2) * W * np.pi / nth; return (dA * p).sum() / dA.sum(), dA.sum()


def line(name, fld, h, run="", diss=0.5, levels=2, edges=True):
    ex = Field.EXACT[fld.a]; t, ins, near = left_over(fld, h, diss, levels, edges=edges); pc = 100 / ex
    print(f"  {name:44s} h {h:.4f}: box {t[0]*pc:+.3f}, Gauss-Bonnet {t[1]*pc:+.3f}, shift term {t[2]*pc:+.3f}, dissipation {t[3]*pc:+.3f}; sum {t[4]*pc:+.3f} | inside, by shells of 0.1M: " + ", ".join(f"{q.sum()*pc:+.2f}" for q in ins) + (f" | the run: {run}" if run else ""), flush=True)


if __name__ == "__main__":
    Field.EXACT = {0.6: 1.71623975, 0.5: 1.76653519, 0.0: 11 / 6}; fine = 1 / 15
    print("Left over by the stencils on the exact field and metric, carried to the average on the horizon, in % of the average. Outside the horizon: the part that counts at first order.\nInside: plain integrals over the shells 0-0.1, 0.1-0.2 and 0.2-0.3M below the horizon, without a weight: no prediction, only how much lies there.")
    for a, zone, runs in ((0.6, (1.3, 1.7), ("+0.58", "-0.76", "")), (0.5, (1.3, 1.7), ("-1.58", "+0.21", "")), (0.0, (1.5, 1.9), ("-0.35", "", ""))):
        f, bare = Field(a, zone), Field(a, None); r = np.array([1.1, 1.3, 1.5, 1.7, f.rp]); print(f"\nspin {a}, switch-off zone {zone[0]}-{zone[1]}M, horizon {f.rp:.4f}M; this field's average {f.modes[0][0]:.6f} against {Field.EXACT[a]:.6f}")
        print("  the field at the equator, with and without the zone: " + ", ".join(f"r {q:.2f}: {u:.3f} / {v:.3f}" for q, u, v in zip(r, f.at(r, 0.0), bare.at(r, 0.0))))
        for h in (0.1, fine, 0.05): print(f"  reading of the exact field at h {h:.4f}: {100*(reading(f, h)[0]/f.modes[0][0]-1):+.5f} %, area {100*(reading(f, h)[1]/(8*np.pi*f.rp)-1):+.5f} %")
        print(f"  the surface cut at l = 6: {100*(reading(f, None, False)[0]/f.modes[0][0]-1):+.5f} %")
        line("without the zone", bare, 0.1)
        if a == 0.6: line("without the zone, five levels", bare, 0.1, levels=5); line("without the zone, box edge not interpolated", bare, 0.1, edges=False)
        for h, run in zip((0.1, fine, 0.05), runs): line("as run" if run else "not run", f, h, run)
        if a == 0.6:
            line("dissipation 0.25", f, 0.1, diss=0.25)
            for z in ((1.0, 1.4), (1.1, 1.5), (1.2, 1.6), (1.3, 1.5)): line(f"zone {z[0]}-{z[1]}M", Field(a, z), 0.1)
            line("spacing 0.09", f, 0.09); line("spacing 0.08", f, 0.08)
