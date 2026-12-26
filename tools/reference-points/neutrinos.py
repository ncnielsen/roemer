"""Reference points of the neutrinos: the leakage scheme's rates and the two-moment scheme.

Leakage (`leakage`): Ruffert, Janka & Schaefer 1996, astro-ph/9509006, appendices A and B (equation numbers below), with the diffusion factor
D = 6 and one of the four heavy-lepton species at a time as Werneck et al. 2023, arXiv:2208.14487, eqs 9 to 13; bremsstrahlung after Burrows,
Reddy & Thompson 2006 with the constants the solver's documentation gives. The Fermi integrals are the fits of Takahashi, El Eid & Hillebrandt
1978; each fit is held against the integral itself, computed here (`fermi`). The nucleons' blocking factors are A13 and A14 as printed. Where
matter is not degenerate they are 1 - Y_e and Y_e (kind=dilute); elsewhere (kind=degenerate) the solver applies only one of the two.

Two moments (`moments`): Radice, Bernuzzi, Perego & Haas 2022, arXiv:2111.14858. Only what defines the scheme is taken from there: the closure is
a mixture of a thin and a thick limit weighted with Minerbo's Eddington factor chi(xi), xi^2 = H_a H^a / J^2; number current n (u^a + H^a/J);
sources S^a = (eta - ka J) u^a - (ka + ks) H^a. The rest follows here from the four-dimensional stress tensor
T^ab = E n^a n^b + F^a n^b + n^a F^b + P^ab: the thick limit is the T^ab = 4/3 J u u + H u + u H + J/3 g with the given E and F_i (four linear
equations for J and H), the fluid's J and H are projections of T^ab, the momentum equation is d_a(sqrt(-g) T^a_k) = sqrt(-g) T^ab d_k g_ab / 2, and
the energy equation -n_b nabla_a T^ab = 0 with nabla_a n_b = -K_ab - n_a D_b ln(lapse).

`implicit`: a state x is chosen and the step's start is x - dt S(x): the solver must come back to x.
`face`: the flux of eqs 24 to 30 from four values, two fluxes, the speed and the opacities."""
import fluid
from common import *

SEED = 20261236
c_ = lambda s: mp.mpf(s)
C, G_, GM = c_("2.99792458e10"), c_("6.67430e-8"), c_("1.3271244e26")
LENGTH, DENSITY = GM / C**2, C**6 / (GM**2 * G_)
MEV, HC, ME, NA, MU, Q = c_("1.602176634e-6"), c_("1.23984198e-10"), c_("0.51099895"), c_("6.02214076e23"), c_("1.66053906660e-24"), c_("1.2935")
SIGMA, ALPHA, CA, CV, FINE, GAMMA0 = c_("1.76e-44"), c_("1.25"), c_("0.5"), c_("0.5") + 2 * c_("0.23"), 1 / c_("137.036"), c_("5.565e-2")

# Takahashi, El Eid & Hillebrandt 1978: polynomial over 1 -+ exp(-b z) above 1e-3, k! e^z / (a e^(b z) + 1) below
HIGH = {2: ([(3, "3"), (1, None, "3.2899")], -1, "1.8246"), 3: ([(4, "4"), (2, None, "4.9348"), (0, None, "11.3644")], 1, "1.9039"),
        4: ([(5, "5"), (3, None, "6.5797"), (1, None, "45.4576")], -1, "1.9484"),
        5: ([(6, "6"), (4, None, "8.2247"), (2, None, "113.6439"), (0, None, "236.5323")], 1, "1.9727")}
LOW = {2: ("0.1092", "0.8908"), 3: ("0.0559", "0.9069"), 4: ("0.0287", "0.9257"), 5: ("0.0147", "0.9431")}


def F(k, z):
    if z > c_("1e-3"):
        terms, sign, b = HIGH[k]
        return sum(z ** t[0] * (1 / c_(t[1]) if len(t) == 2 else c_(t[2])) for t in terms) / (1 + sign * mp.exp(-c_(b) * z))
    a, b = LOW[k]
    return mp.factorial(k) * mp.exp(z) / (c_(a) * mp.exp(c_(b) * z) + 1)


def exact(k, z):
    return -mp.factorial(k) * mp.polylog(k + 1, -mp.exp(z))


def leakage(T, rho, ye, eta_e, eta_n, eta_p, xn, xp, tau):
    """rho in g/cm^3, T in MeV. Opacities (absorption, scattering) in 1/cm, free and effective rates per cm^3 and s."""
    blocked = lambda x: 1 / (1 + mp.exp(x))
    d = mp.exp(eta_p - eta_n)
    ynp = (2 * ye - 1) / (d - 1)  # A13
    ypn = d * ynp  # A14
    eq = eta_e - (eta_n - eta_p) - Q / T
    eta = [eq * (1 - mp.exp(-tau[0])), -eq * (1 - mp.exp(-tau[1])), mp.mpf(0)]  # A3 to A5 with eta_0 = 0
    k0 = SIGMA * NA * rho * (T / ME) ** 2
    full = lambda y, e: y / (1 + 2 * max(e, 0) / 3)  # A8
    ks = k0 * ((1 + 5 * ALPHA**2) / 24 * full(1 - ye, eta_n) + (4 * (CV - 1) ** 2 + 5 * ALPHA**2) / 24 * full(ye, eta_p))
    ax = (1 + 3 * ALPHA**2) / 4
    ka = [k0 * ax * ynp * blocked(eta_e - F(5, eta[0]) / F(4, eta[0])), k0 * ax * ypn * blocked(-eta_e - F(5, eta[1]) / F(4, eta[1])), mp.mpf(0)]
    mean = lambda j, s: F(4 + j, eta[s]) / F(2 + j, eta[s])
    ab = [ka[s] * mean(j, s) for j in (0, 1) for s in R3]
    sc = [ks * mean(j, s) for j in (0, 1) for s in R3]
    pre = SIGMA * C / ME**2
    e8 = 8 * mp.pi / HC**3
    m = lambda k, s: e8 * T ** (k + 1) * F(k, s * eta_e)  # B5 to B7
    beta = [(1 + 3 * ALPHA**2) / 8 * pre * NA * rho * ypn * m(4, 1) * blocked(eta[0] - F(5, eta_e) / F(4, eta_e)),
            (1 + 3 * ALPHA**2) / 8 * pre * NA * rho * ynp * m(4, -1) * blocked(eta[1] - F(5, -eta_e) / F(4, -eta_e)), mp.mpf(0)]
    q_beta = [beta[0] * m(5, 1) / m(4, 1), beta[1] * m(5, -1) / m(4, -1), mp.mpf(0)]
    x = (F(4, eta_e) / F(3, eta_e) + F(4, -eta_e) / F(3, -eta_e)) / 2
    ce, cx = (CV - CA) ** 2 + (CV + CA) ** 2, (CV - CA) ** 2 + (CV + CA - 2) ** 2
    pe = ce / 36 * pre * m(3, 1) * m(3, -1) * blocked(eta[0] - x) * blocked(eta[1] - x)
    px = cx / 9 / 4 * pre * m(3, 1) * m(3, -1) * blocked(-x) ** 2  # B10 for all four
    mean_pair = (m(4, 1) * m(3, -1) + m(4, -1) * m(3, 1)) / (m(3, 1) * m(3, -1)) / 2
    g = GAMMA0 * mp.sqrt((mp.pi**2 + 3 * eta_e**2) / 3)
    y = 1 + g * g / (1 + g) / 2
    pl = mp.pi**3 / (3 * FINE) * pre * T**8 / HC**6 * g**6 * mp.exp(-g) * (1 + g)
    le, lx = CV**2 * pl * blocked(eta[0] - y) * blocked(eta[1] - y), 4 * (CV - 1) ** 2 * pl * blocked(-y) ** 2 / 4  # B12 for all four
    mean_pl = T / 2 * (2 + g * g / (1 + g))
    br = c_("2.9988e7") / 2 * T ** c_("4.5") * rho**2 * (xn**2 + xp**2 + 28 * xn * xp / 3)
    mean_br = c_("6.5428e7") / c_("2.9988e7") * T
    R = [b + p + l + br for b, p, l in zip(beta, (pe, pe, px), (le, le, lx))]
    E = [b + p * mean_pair + l * mean_pl + br * mean_br for b, p, l in zip(q_beta, (pe, pe, px), (le, le, lx))]
    Re, Ee = [], []
    for s in R3:
        n, e = e8 / 2 * T**3 * F(2, eta[s]), e8 / 2 * T**4 * F(3, eta[s])  # B18, B19
        for rate, dens, j, o in ((R[s], n, 0, Re), (E[s], e, 3, Ee)):
            diff = 6 * tau[j + s] ** 2 / (C * (ab[j + s] + sc[j + s]))
            o.append(rate / (1 + diff * rate / dens))
    return ab, sc, R, E, Re, Ee


def write_leakage(out, rng):
    for k in (2, 3, 4, 5):
        z = [-20.0, -3.0, -0.5, 0.0, 0.0005, 0.3, 1.0, 2.5, 6.0, 15.0, 60.0]
        out.point("fermi", k=str(k))
        out.put("z", z)
        out.put("fit", [F(k, c_(x)) for x in z])
        out.put("exact", [exact(k, c_(x)) for x in z])
        print("F_%d: the fit is off by at most %.1e" % (k, max(abs(F(k, c_(x)) / exact(k, c_(x)) - 1) for x in z)))
    for n in range(36):
        kind = "dilute" if n < 20 else "degenerate"
        T, ye = 10 ** rng.uniform(-0.3, 1.7), rng.uniform(0.05, 0.45) if n % 4 else rng.uniform(0.55, 0.7)
        rho = 10 ** (rng.uniform(6, 12) if kind == "dilute" else rng.uniform(12, 14.8)) / float(DENSITY)
        eta_e = rng.uniform(-2, 12)
        d = np.log(ye / (1 - ye)) * (1 if kind == "dilute" else rng.uniform(1.5, 6))
        eta_n = rng.uniform(-9, 2) if kind == "dilute" else rng.uniform(0, 5)
        lt = np.log(T)
        T = mp.exp(c_(float(lt)))
        mu = [float(eta_e * T), float((eta_n + d) * T - Q), float(eta_n * T)]  # e, p, n; mu_p on the neutron's mass
        x = [rng.uniform(0, 1 - ye), rng.uniform(0, ye)]
        tau = [0.0] * 6 if n % 5 == 0 else [10 ** rng.uniform(-3, 2.5) for _ in range(6)]
        m = [mp.mpf(v) for v in mu]
        r = mp.mpf(float(rho)) * DENSITY
        ab, sc, R, E, Re, Ee = leakage(T, r, c_(ye), m[0] / T, m[2] / T, (m[1] + Q) / T, c_(x[0]), c_(x[1]), [c_(t) for t in tau])
        out.point("leakage", kind=kind, below="1" if ye < 0.5 else "0")
        out.put("state", [rho, lt, ye])
        out.put("composition", mu + x)
        out.put("tau", tau)
        out.put("absorption", [v * LENGTH for v in ab])
        out.put("scattering", [v * LENGTH for v in sc])
        for name, v in (("number", R), ("energy", E), ("number_effective", Re), ("energy_effective", Ee)):
            out.put(name, v)
        time = LENGTH / C
        out.put("source_number", [(Re[1] - Re[0]) * MU * time / DENSITY])
        out.put("source_energy", [-(Ee[0] + Ee[1] + 4 * Ee[2]) * MEV * time / (DENSITY * C**2)])


class Cell:
    def __init__(self, c, v):
        self.g, self.al, self.be = full3(big(c["g"])), big(c["alpha"])[0], big(c["beta"])
        self.gi, det = inverse(self.g)
        self.sg = mp.sqrt(det)
        self.G = fluid.lower4(self.g, self.al, self.be)
        self.GI, _ = inverse(self.G)
        self.n = np.array([1 / self.al, *[-b / self.al for b in self.be]], dtype=object)
        v = big(v)
        W = 1 / mp.sqrt(1 - v @ self.g @ v)
        self.u = W * self.n + W * np.array([mp.mpf(0), *v], dtype=object)
        self.space = lambda w: np.array([mp.mpf(0), *w], dtype=object)

    def stress(self, E, F, P):
        Fu = self.space(self.gi @ F)
        T = E * outer(self.n, self.n) + outer(Fu, self.n) + outer(self.n, Fu)
        T[1:, 1:] += P
        return T

    def seen_by(self, T, w):
        """energy, and momentum (upper index) of T for the observer w"""
        wl = self.G @ w
        e = wl @ T @ wl
        return e, -(T @ wl) - e * w

    def thick(self, E, F):
        """P^ij of the tensor that is isotropic to first order in the fluid's frame."""
        ul, nl = self.G @ self.u, self.G @ self.n

        def tensor(x):  # J and H_i; H_0 from H_a u^a = 0
            Hl = np.array([-(x[1:] @ self.u[1:]) / self.u[0], *x[1:]], dtype=object)
            H = self.GI @ Hl
            return mp.mpf(4) / 3 * x[0] * outer(self.u, self.u) + outer(H, self.u) + outer(self.u, H) + x[0] / 3 * self.GI

        def of(x):
            e, f = self.seen_by(tensor(x), self.n)
            return np.array([e, *(self.G @ f)[1:]], dtype=object)

        A = np.array([of(np.array([mp.mpf(int(i == j)) for i in R4], dtype=object)) for j in R4], dtype=object).T
        x = inverse(A)[0] @ np.array([E, *F], dtype=object)
        T = tensor(x)
        h = self.GI + outer(self.n, self.n)  # projector, both indices up
        low = self.G @ T @ self.G
        return (h @ low @ h)[1:, 1:]

    def closure(self, E, F):
        Fu = self.gi @ F
        F2 = F @ Fu
        thin = E * outer(Fu, Fu) / F2 if F2 > 0 else E / 3 * self.gi
        thick = self.thick(E, F)

        def at(xi):
            chi = mp.mpf(1) / 3 + xi**2 * (6 - 2 * xi + 6 * xi**2) / 15
            P = (3 * chi - 1) / 2 * thin + 3 * (1 - chi) / 2 * thick
            J, H = self.seen_by(self.stress(E, F, P), self.u)
            return mp.sqrt(max(mp.mpf(0), H @ self.G @ H)) / J - xi, chi, P, J, H

        grid = [mp.mpf(k) / 24 for k in range(25)]
        v = [at(x)[0] for x in grid]
        cross = [k for k in range(24) if v[k] > 0 >= v[k + 1] or v[k] < 0 <= v[k + 1]]
        if len(cross) != 1:
            return None
        lo, hi = grid[cross[0]], grid[cross[0] + 1]
        for _ in range(110):
            mid = (lo + hi) / 2
            if at(mid)[0] > 0:
                lo = mid
            else:
                hi = mid
        return at(lo)

    def sources(self, J, H, eta, ka, ks):
        """-n_a S^a and S_i, times the lapse"""
        S = (eta - ka * J) * self.u - (ka + ks) * H
        low = self.G @ S
        return np.array([-(low @ self.n), *low[1:]], dtype=object) * self.al


def write_moments(out, rng):
    n = made = 0
    while made < 30:
        n += 1
        c = fluid.random_point(rng, False, False)
        gf = np.array(full3(big(c["g"])).astype(float))
        low = np.linalg.cholesky(gf)
        dirn = lambda: (lambda e: e / np.sqrt(e @ e))(rng.nor(1, (3,)))
        v = np.linalg.inv(low).T @ (dirn() * [0.0, 0.2, 0.6, 0.9][made % 4] * rng.uniform(0.7, 1))
        cell = Cell(c, v)
        E = 10 ** rng.uniform(-8, 0)
        ratio = [0.0, 0.05, 0.4, 0.8, 0.98][made % 5]
        Fl = low @ (dirn() * ratio * E)
        got = cell.closure(mp.mpf(E), big(Fl))
        if got is None:
            continue
        _, chi, P, J, H = got
        N = 10 ** rng.uniform(-8, 0)
        T = cell.stress(mp.mpf(E), big(Fl), P)
        # u_a H^a = 0, and the number: -n_a (u^a + H^a/J) = Gamma
        gam = -((cell.G @ cell.n) @ (cell.u + H / J))
        root = cell.al * cell.sg
        out.point("moments", ratio=ratio)
        dg, dal, dbe, K = rng.nor(0.3, (3, 6)), rng.nor(0.3, (3,)), rng.nor(0.3, (3, 3)), rng.nor(0.3, (6,))
        out.put("metric", np.concatenate([c["g"], K, c["alpha"], c["beta"], dal, dbe.ravel(), dg.ravel()]))
        out.put("velocity", v)
        out.put("radiation", [N, E, *Fl])
        out.put("closure", [chi, J, gam])
        out.put("pressure", [P[i, j] for i, j in S6])
        out.put("flow", (cell.G @ H)[1:])
        mixed = T @ cell.G
        flux = []
        for a in R3:
            cur = -(T[1 + a] @ (cell.G @ cell.n))
            num_ = mp.mpf(N) / gam * (cell.u[1 + a] + H[1 + a] / J)
            flux += [root * num_, root * cur] + [root * mixed[1 + a, 1 + k] for k in R3]
        out.put("flux", flux)
        Kf, dgf, dal, dbe = full3(big(K)), [full3(big(d)) for d in dg], big(dal), big(dbe)
        Fu = cell.gi @ big(Fl)
        momentum = []
        for k in R3:  # d_k g_ab of the four-metric
            d4 = zeros(4, 4)
            bl = cell.g @ cell.be
            dbl = dgf[k] @ cell.be + cell.g @ dbe[k]
            d4[0, 0] = -2 * cell.al * dal[k] + dbe[k] @ bl + cell.be @ dbl
            d4[0, 1:] = d4[1:, 0] = dbl
            d4[1:, 1:] = dgf[k]
            momentum.append(root / 2 * np.sum(T * d4))
        out.put("geometry", [root * (np.sum(P * Kf) - Fu @ dal / cell.al), *momentum])
        out.put("seen", [mp.mpf(E), *big(Fl), *[(cell.g @ P @ cell.g)[i, j] for i, j in S6], np.sum(P * cell.g)])
        # the implicit step; not at F = 0, where the thin limit has no direction and the equations jump
        for _ in range(4000 if ratio else 0):
            dt, ka, ks = 10 ** rng.uniform(-2, 0), 10 ** rng.uniform(-2, 3), 10 ** rng.uniform(-2, 3)
            eta, ka0, eta0 = float(J) * ka * rng.uniform(0, 1.3), 10 ** rng.uniform(-2, 3), N * 10 ** rng.uniform(-2, 3)
            x = np.array([mp.mpf(E), *big(Fl)], dtype=object)
            start = x - mp.mpf(dt) * cell.sources(J, H, mp.mpf(eta), mp.mpf(ka), mp.mpf(ks))
            number = mp.mpf(N) - mp.mpf(dt) * cell.al * (mp.mpf(eta0) - mp.mpf(ka0) * mp.mpf(N) / gam)
            if start[0] > 0 and number > 0 and start[1:] @ cell.gi @ start[1:] < mp.mpf("0.98") * start[0] ** 2:
                out.put("coefficients", [dt, eta, ka, ks, eta0, ka0])
                out.put("start", [number, *start])
                break
        made += 1
    print("moments: %d of %d draws have one solution of the closure" % (made, n))
    for n in range(24):
        u = np.cumsum(rng.nor(1, (4,)) + [1.0, 0.0, -1.0][n % 3])
        f = rng.nor(1, (2,))
        speed, kl, kr, h = rng.uniform(0.3, 2), 10 ** rng.uniform(-2, 2), 10 ** rng.uniform(-2, 2), rng.uniform(0.1, 1)
        q, s = big(u), mp.mpf(speed)
        up, mid, down = q[1] - q[0], q[2] - q[1], q[3] - q[2]
        phi = max(mp.mpf(0), min(mp.mpf(1), up / mid, down / mid))
        A = min(mp.mpf(1), 1 / (mp.mpf(h) * (mp.mpf(kl) + mp.mpf(kr)) / 2))
        if up * mid < 0 and mid * down < 0:
            A = mp.mpf(1)
        high = (mp.mpf(f[0]) + mp.mpf(f[1])) / 2
        out.point("face")
        out.put("values", u)
        out.put("ends", f)
        out.put("numbers", [speed, kl, kr, h])
        out.put("flux", [high - A * (1 - phi) * s * mid / 2])


def main():
    rng = Random(SEED)
    out = File("neutrinos.txt", SEED, """Neutrinos (neutrinos.py). fermi: F_k(z), fit and integral.
leakage: state: rho (G = c = M_sun = 1), ln(T/MeV), Y_e; composition: mu_e, mu_p, mu_n (MeV), X_n, X_p; opacities (1/length, code units) of nu_e, anti-nu_e, one
heavy species, for number then energy; free and effective rates per cm^3 and s (MeV); the fluid's sources in code units.
moments: metric as in fluid.txt; radiation: N, E, F_i without sqrt(g); closure: chi, J, Gamma; pressure P^ij; flow H_i; flux by axis, geometry: with sqrt(g);
coefficients: dt, eta, kappa_a, kappa_s, eta_0, kappa_a0; start: the state from which the implicit step leads to `radiation`.""")
    write_leakage(out, rng)
    write_moments(out, rng)
    out.close()


if __name__ == "__main__":
    main()
