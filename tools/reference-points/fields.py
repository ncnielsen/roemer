"""Reference points of light, massive vector fields and scalar fields as matter: time derivatives and stress-energy, from the covariant equations.

Light:  d_a(sqrt(-g) F^ab)/sqrt(-g) = -4 pi (rho_e n^b + J^b), the same for the dual tensor without charges, with
        F^ab = n^a E^b - n^b E^a + eps^abc B_c, dual F^ab = n^a B^b - n^b B^a - eps^abc E_c (eps^ijk = [ijk]/sqrt(gamma)). The tensor's part along the
        slice gives d_t E^i, d_t B^i; the charges are whatever the divergences are. With cleaning (Palenzuela, Lehner & Yoshida 2010,
        arXiv:0911.3889, eqs 23 to 30): + g^ab d_a Psi = kappa n^b Psi on both sides of the equation, with the sign of kappa that damps Psi (the
        preprint prints the other with its signs of F and n).
Proca:  (Zilhao, Witek & Cardoso 2015, arXiv:1505.00797, eqs 2.10 to 2.16) F = dA, nabla_a F^ab - g^ab d_a Z = mu^2 A^b - kappa n^b Z,
        nabla_a A^a = -Z, A_a = a_a + n_a Phi. b^i = [ijk] d_j a_k obeys d_t F_jk + d_j F_k0 + d_k F_0j = 0.
Scalar: nabla^a nabla_a phi = V' phi with V'(|phi|^2), Pi = n^a d_a phi; V: Liebling & Palenzuela 2023 (Living Rev. Relativ.), eqs 12 and 50; the
        solitonic one Helfer et al. 2019, arXiv:1802.06733: |phi|^2 (1 - 2 |phi|^2/s^2)^2.
Stress-energy T_ab: light (F_ac F_b^c - g F^2/4)/(4 pi); Proca F_ac F_b^c - g F^2/4 + mu^2 (A_a A_b - g A^2/2) for each part; scalar
        d_a phi d_b phi - g (d phi^2 + V)/2 for each part, V once. Of it n^a n^b T_ab, -n^a T_ai, T_ij and its trace.

Everything is a function of the place that is linear in the given values and derivatives; its derivatives are differences over 1e-15 with
50 digits. d_t sqrt(gamma) = sqrt(gamma)(-alpha K + D_i beta^i)."""
import fluid
from common import *

SEED = 20261237
STEP = mp.mpf(10) ** -16
EPS = {(0, 1, 2): 1, (1, 2, 0): 1, (2, 0, 1): 1, (0, 2, 1): -1, (2, 1, 0): -1, (1, 0, 2): -1}


def cross(a, b):
    return np.array([sum(s * a[j] * b[k] for (i, j, k), s in EPS.items() if i == l) for l in R3], dtype=object)


class Slice:
    """The geometry at a displacement x from the point."""

    def __init__(self, geo, x):
        at = lambda k: geo[k][0] + sum(x[a] * geo[k][1][a] for a in R3)
        self.g, self.al, self.be = full3(at("g")), at("alpha")[0], at("beta")
        self.gi, det = inverse(self.g)
        self.sg = mp.sqrt(det)
        self.G = fluid.lower4(self.g, self.al, self.be)
        self.GI, _ = inverse(self.G)
        self.root = self.al * self.sg
        self.n = np.array([1 / self.al, *(-self.be / self.al)], dtype=object)

    def tensor(self, E, B):
        """F^ab with E^i = F^ia n_a and B^i of the dual."""
        e = np.array([mp.mpf(0), *E], dtype=object)
        F = outer(self.n, e) - outer(e, self.n)
        Bl = self.g @ B
        for (i, j, k), s in EPS.items():
            F[1 + i, 1 + j] += s * Bl[k] / self.sg
        return F

    def dual(self, E, B):
        return self.tensor(B, -E)

    def spacetime(self, spatial, normal):
        """A covector from its part in the slice and -n^a A_a."""
        return np.array([self.be @ spatial - self.al * normal, *spatial], dtype=object)


class Point:
    def __init__(self, rng):
        c = fluid.random_point(rng, False, False)
        self.geo = {"g": (big(c["g"]), big(rng.nor(0.3, (3, 6)))), "alpha": (big(c["alpha"]), big(rng.nor(0.3, (3, 1)))), "beta": (big(c["beta"]), big(rng.nor(0.3, (3, 3))))}
        self.K = mp.mpf(rng.gauss(0, 0.5))
        self.s = Slice(self.geo, [mp.mpf(0)] * 3)
        dbe = self.geo["beta"][1]
        self.dln = -self.s.al * self.K + sum(self.d(lambda s, x: s.sg * s.be[a])[a] for a in R3) / self.s.sg  # d_t ln sqrt(gamma)

    def d(self, f):
        """d_i of f(slice, x), stacked first."""
        out = []
        for a in R3:
            x = [STEP if b == a else mp.mpf(0) for b in R3]
            y = [-v for v in x]
            out.append((f(Slice(self.geo, x), x) - f(Slice(self.geo, y), y)) / (2 * STEP))
        return out

    def divergence(self, f):
        """sum_i d_i(f[i])"""
        d = self.d(f)
        return sum(d[a][a] for a in R3)

    def write(self, out):
        self.metric = np.concatenate([self.geo["g"][0], self.geo["alpha"][0], self.geo["beta"][0], self.geo["g"][1].ravel(), self.geo["alpha"][1].ravel(), self.geo["beta"][1].ravel(), [self.K]])
        out.put("geometry", self.metric)

    def matter(self, T):
        n, G = self.s.n, T
        S = -(n @ T)[1:]
        return [n @ T @ n, *S, *[T[1 + i, 1 + j] for i, j in S6], np.sum(self.s.gi * T[1:, 1:])]


def linear(rng, n, scale=1.0):
    v, d = big(rng.nor(scale, (n,))), big(rng.nor(scale, (n, 3)))
    return v, d, lambda x: v + d @ np.array(x, dtype=object)


def vector_rate(p, tensor, scalar, right):
    """d_t V^i for V^i = E^i in F: the part of d_a(sqrt(-g) F^ab)/sqrt(-g) + g^ab d_a scalar = right^b along the slice, sqrt(-g) F^0i = sqrt(gamma) V^i.
    d_t scalar and d_t of anything along n drop out."""
    s = p.s
    F0 = tensor(s, [mp.mpf(0)] * 3)
    V = s.root * F0[0, 1:] / s.sg
    div = [p.divergence(lambda q, x, b=b: q.root * tensor(q, x)[1:, b]) / s.root for b in R4]
    # X^i - n^i (n_b X^b)(-1) = X^i - n^i alpha X^0 for X = left - right; X^i holds (d_t(sqrt(gamma) V^i))/sqrt(-g)
    grad = np.array([mp.mpf(0), *scalar], dtype=object)
    known = np.array([div[b] - right[b] for b in R4], dtype=object) + s.GI @ grad
    along = known[1:] - s.n[1:] * s.al * known[0]
    # d_t scalar enters as g^0b, whose part along the slice vanishes: g^0i - n^i alpha g^00 = 0
    assert max(abs(s.GI[0, 1 + i] - s.n[1 + i] * s.al * s.GI[0, 0]) for i in R3) < mp.mpf(10) ** -30
    return -s.al * along - p.dln * V


def light(out, rng, n):
    p = Point(rng)
    v, d, at = linear(rng, 8)
    J, kappa = big(rng.nor(1, (3,))), mp.mpf(rng.uniform(0.1, 3))
    F = lambda s, x: s.tensor(at(x)[:3], at(x)[3:6])
    D = lambda s, x: s.dual(at(x)[:3], at(x)[3:6])
    s = p.s
    J4 = np.array([mp.mpf(0), *J], dtype=object)
    zero = zeros(3)
    plain = [*vector_rate(p, F, zero, -4 * mp.pi * J4), *vector_rate(p, D, zero, 0 * J4)]
    out.point("light", kappa=kappa)
    p.write(out)
    out.put("fields", v)
    out.put("gradients", d)
    out.put("current", J)
    out.put("rates_with_current", plain)
    rates = [*vector_rate(p, F, d[6], v[6] * kappa * s.n), *vector_rate(p, D, d[7], v[7] * kappa * s.n)]
    for t, k in ((F, 6), (D, 7)):  # b = 0: d_i(sqrt(-g) F^i0)/sqrt(-g) + g^00 d_t Psi + g^0i d_i Psi = kappa n^0 Psi
        div = p.divergence(lambda q, x: q.root * t(q, x)[1:, 0]) / s.root
        rates.append((kappa * s.n[0] * v[k] - div - s.GI[0, 1:] @ d[k]) / s.GI[0, 0])
    out.put("rates", rates)
    Fu = F(s, [mp.mpf(0)] * 3)
    Fl = s.G @ Fu @ s.G.T
    T = (Fl @ s.GI @ Fl.T - s.G * np.sum(Fl * Fu) / 4) / (4 * mp.pi)
    out.put("matter", p.matter(T))


def proca(out, rng, n):
    p = Point(rng)
    mu, kappa = mp.mpf(rng.uniform(0.3, 2)), mp.mpf(rng.uniform(0.1, 2))
    s = p.s
    out.point("proca", mu=mu, kappa=kappa)
    p.write(out)
    all_v, all_d, all_r = np.empty(22, dtype=object), np.empty((22, 3), dtype=object), np.empty(22, dtype=object)
    T = zeros(4, 4)
    for c in (0, 1):
        phi, dphi, phi_at = linear(rng, 1)
        z, dz, z_at = linear(rng, 1)
        a, da, a_at = linear(rng, 3)
        e, de, e_at = linear(rng, 3)
        # b = curl a at the point (a double, and a's derivatives made to fit it); its derivatives without divergence
        b = big(np.array([float(sum(sg * da[k][j] for (i, j, k), sg in EPS.items() if i == l)) for l in R3]))
        db = big(rng.nor(1, (3, 3)))
        db[2][2] = mp.mpf(float(-(db[0][0] + db[1][1])))
        b_at = lambda x: b + db @ np.array(x, dtype=object)
        F = lambda q, x: q.tensor(e_at(x), b_at(x) / q.sg)
        lower = lambda q, x: q.G @ F(q, x) @ q.G.T
        Al = s.spacetime(a, phi[0])
        A = s.GI @ Al
        r = np.empty(11, dtype=object)
        x0 = [mp.mpf(0)] * 3
        # nabla_a A^a = -Z: d_t(sqrt(-g) A^0) + d_i(sqrt(-g) A^i) = -sqrt(-g) Z, sqrt(-g) A^0 = sqrt(gamma) Phi
        up = lambda q, x: q.root * (q.GI @ q.spacetime(a_at(x), phi_at(x)[0]))[1:]
        phidot = -s.al * z[0] - p.divergence(up) / s.sg - p.dln * phi[0]
        # d_t a_i = F_0i + d_i A_0
        A0 = p.d(lambda q, x: q.spacetime(a_at(x), phi_at(x)[0])[0])
        Fl = lower(s, x0)
        adot = [Fl[0, 1 + i] + A0[i] for i in R3]
        edot = vector_rate(p, F, -dz[0], mu**2 * A - kappa * z[0] * s.n)
        W = p.d(lambda q, x: lower(q, x)[0, 1:])  # W[j][k] = d_j F_0k
        bdot = [sum(sg * W[j][k] for (i, j, k), sg in EPS.items() if i == l) for l in R3]
        div = p.divergence(lambda q, x: q.root * F(q, x)[1:, 0]) / s.root
        zdot = (div - s.GI[0, 1:] @ dz[0] - mu**2 * A[0] + kappa * s.n[0] * z[0]) / s.GI[0, 0]
        for o, m, val, der, rate in ((c, 1, phi, dphi, [phidot]), (2 + 3 * c, 3, a, da, adot), (8 + 3 * c, 3, e, de, edot), (14 + 3 * c, 3, b, db, bdot), (20 + c, 1, z, dz, [zdot])):
            all_v[o : o + m], all_d[o : o + m], all_r[o : o + m] = val, der, rate
        T += Fl @ s.GI @ Fl.T - s.G * np.sum(Fl * F(s, x0)) / 4 + mu**2 * (outer(Al, Al) - s.G * (Al @ A) / 2)
    out.put("fields", all_v)
    out.put("gradients", all_d)
    out.put("rates", all_r)
    out.put("matter", p.matter(T))


def scalar(out, rng, n):
    kinds = [("real", lambda a: mp.mpf(0), 0.0)]
    lam, sigma = mp.mpf(rng.uniform(0.5, 40)), mp.mpf(rng.uniform(0.3, 2))
    kinds += [("mini", lambda a: a, 0.0), ("self", lambda a: a + lam * a**2 / 2, lam), ("solitonic", lambda a: a * (1 - 2 * a / sigma**2) ** 2, sigma)]
    name, V, number = kinds[n % 4]
    p = Point(rng)
    s = p.s
    parts = 1 if name == "real" else 2
    v, d, at = linear(rng, 5 * parts, 0.6)
    ph, pi, ps = (lambda c: c), (lambda c: parts + c), (lambda c: 2 * parts + 3 * c)
    size = sum(v[ph(c)] ** 2 for c in range(parts))
    slope = (V(size + STEP) - V(size - STEP)) / (2 * STEP)
    rates = np.empty(5 * parts, dtype=object)
    T = -s.G * V(size) / 2
    for c in range(parts):
        cov = lambda q, x: q.spacetime(at(x)[ps(c) : ps(c) + 3], -at(x)[pi(c)])  # d_a phi, n^a d_a phi = Pi
        D = cov(s, [mp.mpf(0)] * 3)
        rates[ph(c)] = D[0]
        rates[ps(c) : ps(c) + 3] = p.d(lambda q, x: cov(q, x)[0])
        # d_a(sqrt(-g) g^ab d_b phi) = sqrt(-g) V' phi, sqrt(-g) g^0b d_b phi = -sqrt(gamma) Pi
        flow = p.divergence(lambda q, x: q.root * (q.GI @ cov(q, x))[1:])
        rates[pi(c)] = (flow - s.root * slope * v[ph(c)]) / s.sg - p.dln * v[pi(c)]
        T = T + outer(D, D) - s.G * (D @ s.GI @ D) / 2
    out.point("scalar", potential=name, number=number)
    p.write(out)
    out.put("fields", v)
    out.put("gradients", d)
    out.put("rates", rates)
    out.put("matter", p.matter(T))


def main():
    rng = Random(SEED)
    out = File("fields.txt", SEED, """Light, Proca and scalar fields as matter (fields.py).
geometry: gamma (6), lapse, shift (3), d_k gamma (3 x 6), d_k lapse (3), d_k beta^i (3 x 3), K; fields and gradients (d_x, d_y, d_z of each) in the solver's order;
rates: their time derivatives; matter: E, S_i, S_ij, S. light: E^i, B^i, Psi, phi; rates_with_current: of E^i, B^i without cleaning, with a current.""")
    for make, count in ((light, 12), (proca, 12), (scalar, 16)):
        for n in range(count):
            make(out, rng, n)
    out.close()


if __name__ == "__main__":
    main()
