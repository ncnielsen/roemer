"""Reference points of the equations of state and of the recovery of the primitive variables.

Equations of state: the Gamma law; piecewise polytropes, p = K_i rho^G_i with K_i from continuity and eps from d eps = p d rho / rho^2, with the
fits of Read, Lackey, Owen & Friedman 2009, arXiv:0812.2163, Tables II and III, and a thermal part p = p_cold + (G_th - 1) rho (eps - eps_cold);
tables on uniform nodes of ln rho, ln T, Y_e, linear in each between the nodes for ln p, ln(eps + shift) and the other quantities (O'Connor &
Ott 2010, arXiv:0912.2393, sec. 4: the shift because eps is negative where matter is bound), a state outside taken at the nearest edge;
beta equilibrium where mu_nu = 0. Sound speed: c_s^2 h = dp/drho at fixed eps + (p/rho^2) dp/deps.

Recovery: a state (rho, v^i, p) is chosen, its conserved variables come from the four-dimensional tensors of fluid.py, rounded to doubles, and the
solver must find the state again. `loss` says how far the rounding of the input alone moves each answer: the sum over the inputs of
|d answer / d input| |input|, from the inverse of the Jacobian; the tests measure errors in units of it.

Bound matter: with eps < 0 and little motion tau is negative, which is legitimate (the energy shift is a table's own, the conserved energy is
not shifted)."""
import fluid
from common import *

SEED = 20261235
G_CGS, C_CGS, GM_SUN = mp.mpf("6.67430e-8"), mp.mpf("2.99792458e10"), mp.mpf("1.3271244e26")
DENSITY = C_CGS**6 / (GM_SUN**2 * G_CGS)  # c^6/(G^3 M^2), G M given


class Gas:
    def __init__(self, gamma):
        self.gamma = mp.mpf(gamma)

    def eps(self, rho, p):
        return p / ((self.gamma - 1) * rho)


class Polytropes:
    def __init__(self, k0, gammas, densities, thermal):
        self.G, self.rho, self.th = [mp.mpf(g) for g in gammas], [mp.mpf(d) for d in densities], mp.mpf(thermal)
        self.K = [mp.mpf(k0)]
        for r, g, h in zip(self.rho, self.G, self.G[1:]):
            self.K.append(self.K[-1] * r ** (g - h))

    def piece(self, rho):
        return sum(rho > r for r in self.rho)

    def cold(self, rho):
        """p, and eps = the integral of p / rho^2 from zero density."""
        edges = [mp.mpf(0)] + self.rho
        i = self.piece(rho)
        e = mp.mpf(0)
        for j in range(i + 1):
            top = rho if j == i else self.rho[j]
            part = lambda r: self.K[j] * r ** (self.G[j] - 1) / (self.G[j] - 1) if r > 0 else mp.mpf(0)
            e += part(top) - part(edges[j])
        return self.K[i] * rho ** self.G[i], e

    def eps(self, rho, p):
        pc, ec = self.cold(rho)
        return ec + (p - pc) / ((self.th - 1) * rho)

    def pressure(self, rho, eps):
        pc, ec = self.cold(rho)
        return pc + (self.th - 1) * rho * (eps - ec)


def read_fit(log_p1, *core):
    """Read et al.: the SLy crust (Table II, K in g/cm^3 units of p/c^2) and three core pieces, divided at 10^14.7 and 10^15 g/cm^3."""
    crust = [("6.80110e-9", "1.58425", "2.44034e7"), ("1.06186e-6", "1.28733", "3.78358e11"), ("5.32697e1", "0.62223", "2.62780e12"), ("3.99874e-8", "1.35692", None)]
    k = mp.mpf(crust[0][0])
    G = [mp.mpf(c[1]) for c in crust] + [mp.mpf(g) for g in core]
    d = [mp.mpf(c[2]) for c in crust[:3]]
    last = k
    for r, g, h in zip(d, G, G[1:]):
        last *= r ** (g - h)
    r1 = mp.mpf(10) ** mp.mpf("14.7")
    k1 = mp.mpf(10) ** mp.mpf(log_p1) / C_CGS**2 / r1 ** G[4]
    d += [(last / k1) ** (1 / (G[4] - G[3])), r1, mp.mpf(10) ** 15]
    return Polytropes(k * DENSITY ** (G[0] - 1), G, [x / DENSITY for x in d], 2)


class Table:
    """Node values are doubles; the rest is exact."""
    AXES = [(-16.0, -6.0, 6), (-3.0, 4.0, 5), (0.05, 0.5, 4)]
    SHIFT, COLD = 0.02, 0.09

    def __init__(self, rng):
        (x0, x1, nx), (y0, y1, ny), (z0, z1, nz) = self.AXES
        self.n = (nx, ny, nz)
        self.q = {}
        cold = {(i, k): (1 + 0.05 * rng.uniform(-1, 1), 1 + 0.05 * rng.uniform(-1, 1)) for i in range(nx) for k in range(nz)}  # not of T: p and eps rise with T
        for k in range(nz):
            for j in range(ny):
                for i in range(nx):
                    rho = np.exp(x0 + (x1 - x0) * i / (nx - 1))
                    T = np.exp(y0 + (y1 - y0) * j / (ny - 1))
                    ye = z0 + (z1 - z0) * k / (nz - 1)
                    r = lambda s: 1 + s * rng.uniform(-1, 1)
                    # nucleons bound by about 1 per cent of their mass where it is cold, a gas where it is hot (T in MeV of 939)
                    p = rho * T / 939 * r(0.05) + 20 * rho**2 * (1 + ye) * cold[i, k][0] + 1e-14 * T**4
                    e = 1.5 * T / 939 * r(0.02) + 20 * rho * cold[i, k][1] - 0.009 * (1 - 0.3 * (ye - 0.4) ** 2) / (1 + (T / 5) ** 2) + 3e-14 * T**4 / rho
                    mu = 30 * (ye - 0.2) * r(0.05) + 0.4 * (x0 + (x1 - x0) * i / (nx - 1) + 11)
                    comp = [rng.uniform(-20, 100) for _ in range(3)] + [rng.uniform(0, 1), rng.uniform(0, 1)]
                    self.q[i, j, k] = [p, e, rng.uniform(0, 1), rng.uniform(0, 1), mu] + comp

    def rows(self):
        nx, ny, nz = self.n
        return [self.q[i, j, k] for k in range(nz) for j in range(ny) for i in range(nx)]

    def node(self, c, i, j, k):
        v = mp.mpf(self.q[i, j, k][c])
        return mp.log(v) if c == 0 else mp.log(v + mp.mpf(self.SHIFT)) if c == 1 else v

    def locate(self, a, v):
        lo, hi, n = self.AXES[a]
        lo, hi = mp.mpf(lo), mp.mpf(hi)
        s = (min(max(v, lo), hi) - lo) * (n - 1) / (hi - lo)
        i = min(int(mp.floor(s)), n - 2)
        return i, s - i

    def in_plane(self, c, x, j, z):
        (i, f), (k, g) = self.locate(0, x), self.locate(2, z)
        return sum((f if a else 1 - f) * (g if b else 1 - g) * self.node(c, i + a, j, k + b) for a in (0, 1) for b in (0, 1))

    def at(self, c, x, y, z):
        j, f = self.locate(1, y)
        return (1 - f) * self.in_plane(c, x, j, z) + f * self.in_plane(c, x, j + 1, z)

    def temperature(self, c, x, z, target):
        """ln T where quantity c (rising with T) has this value; the edge beyond the ends."""
        y0, y1, n = self.AXES[1]
        v = [self.in_plane(c, x, j, z) for j in range(n)]
        assert all(b > a for a, b in zip(v, v[1:])), "not rising with temperature"
        node = lambda j: mp.mpf(y0) + (mp.mpf(y1) - mp.mpf(y0)) * j / (n - 1)
        if target <= v[0]:
            return node(0)
        for j in range(n - 1):
            if target <= v[j + 1]:
                return node(j) + (node(j + 1) - node(j)) * (target - v[j]) / (v[j + 1] - v[j])
        return node(n - 1)

    def p(self, x, y, z):
        return mp.exp(self.at(0, x, y, z))

    def e(self, x, y, z):
        return mp.exp(self.at(1, x, y, z)) - mp.mpf(self.SHIFT)

    def equilibrium(self, x):
        """Y_e where mu_nu = 0 on the cold slice: at the density nodes, linear between them in ln rho."""
        z0, z1, n = self.AXES[2]
        j, f = self.locate(1, mp.log(mp.mpf(self.COLD)))
        z = lambda k: mp.mpf(z0) + (mp.mpf(z1) - mp.mpf(z0)) * k / (n - 1)
        out = []
        for i in range(self.n[0]):
            m = [(1 - f) * self.node(4, i, j, k) + f * self.node(4, i, j + 1, k) for k in range(n)]
            k = next(k for k in range(n - 1) if (m[k] < 0) != (m[k + 1] < 0))
            out.append(z(k) + (z(k + 1) - z(k)) * m[k] / (m[k] - m[k + 1]))
        i, f = self.locate(0, x)
        return (1 - f) * out[i] + f * out[i + 1]


class AtYe:
    def __init__(self, table, ye):
        self.t, self.ye = table, mp.mpf(ye)

    def eps(self, rho, p):
        x = mp.log(rho)
        return self.t.e(x, self.t.temperature(0, x, self.ye, mp.log(p)), self.ye)


def recovery(out, name, rng, eos, rho, p, W, magnetised, **options):
    c = fluid.random_point(rng, False, False)
    gf = np.array(full3(big(c["g"])).astype(float))
    v = rng.nor(1, (3,))
    v = v / np.sqrt(v @ gf @ v) * np.sqrt(1 - 1 / W**2)
    e = rng.nor(1, (3,))
    e = e / np.sqrt(e @ gf @ e) * np.sqrt(rho * 10 ** rng.uniform(-3, 1)) if magnetised else e * 0
    g = full3(big(c["g"]))
    G = fluid.lower4(g, big(c["alpha"])[0], big(c["beta"]))
    GI, _ = inverse(G)
    al = big(c["alpha"])[0]
    sq = al * mp.sqrt(inverse(g)[1])

    def conserved(x):
        r, pr = x[0], x[4]
        ratio = pr / (r * eos.eps(r, pr))  # the Gamma law with this eps: only its enthalpy enters
        return np.array(fluid.densities(1 + ratio, G, GI, al, big(c["beta"]), sq, np.array(x[:5], dtype=object), x[5:])[0], dtype=object)

    x0 = [mp.mpf(float(y)) for y in [rho, *v, p, *e]]
    U = conserved(x0)
    J = zeros(5, 8)
    for k in range(8):
        size = abs(x0[k]) if k in (0, 4) else mp.mpf(1) if k < 4 else mp.sqrt(rho)
        d = size * mp.mpf(10) ** -15
        up, down = list(x0), list(x0)
        up[k], down[k] = up[k] + d, down[k] - d
        J[:, k] = (conserved(up) - conserved(down)) / (2 * d)
    inv, _ = inverse(J[:, :5])
    by_field = inv @ J[:, 5:]
    scale = [abs(U[0])] + [abs(u) for u in U[1:4]] + [abs(U[4]) + abs(U[0])]
    loss = [sum(abs(inv[i, k]) * scale[k] for k in range(5)) + sum(abs(by_field[i, k]) * abs(x0[5 + k]) for k in R3) for i in range(5)]
    out.point(name, **options)
    out.put("metric", np.concatenate([c["g"], np.zeros(6), c["alpha"], c["beta"], np.zeros(30)]))
    if magnetised:
        out.put("field", e)
    out.put("conserved", U)
    out.put("primitives", x0[:5])
    out.put("loss", loss)
    return U


def sound(eos, rho, eps, p, pressure):
    d = mp.mpf(10) ** -18
    chi = (pressure(rho * (1 + d), eps) - pressure(rho * (1 - d), eps)) / (2 * d * rho)
    kap = (pressure(rho, eps + d) - pressure(rho, eps - d)) / (2 * d)
    h = 1 + eps + p / rho
    return (chi + p / rho**2 * kap) / h


def main():
    rng = Random(SEED)
    out = File("matter.txt", SEED, """Equations of state and the recovery of the primitive variables (matter.py).
polytropes: k0, gammas, densities, thermal; state: rho, p; answer: p_cold, eps_cold, eps, c_s^2; fit: fits of Read et al., rho: p, eps in units G = c = M_sun = 1
table: its axes (ends and nodes of ln rho, ln T, Y_e), shift, cold temperature, node values (Y_e outermost, then T, then rho): p, eps, chi, kappa, mu_nu and
five of composition; lookup: at rho, ln T, Y_e: p, eps, chi, kappa, composition; by_p, by_eps: ln T at rho, Y_e of this p, eps; cold: Y_e, p, eps in beta equilibrium.
gas, hybrid, tabulated: metric as in fluid.txt; field: B^i; conserved: sqrt(g) (D, S_i, tau); primitives: rho, v^i, p; loss: matter.py.""")
    laws = []
    for n in range(4):
        gammas = [rng.uniform(1.3, 1.6), rng.uniform(2.2, 3), rng.uniform(2.5, 3.3)]
        densities = [10 ** rng.uniform(-4, -3.5), 10 ** rng.uniform(-3, -2.7)]
        k0, th = rng.uniform(0.05, 0.1), rng.uniform(1.5, 2)
        law = Polytropes(k0, gammas, densities, th)
        laws.append((law, k0, gammas, densities, th))
        for _ in range(6):
            rho = 10 ** rng.uniform(-5, -2.3)
            pc, ec = law.cold(mp.mpf(rho))
            p = float(pc * mp.mpf(1 + 10 ** rng.uniform(-2, 1)))
            e = law.eps(mp.mpf(rho), mp.mpf(p))
            out.point("polytropes", number=str(n), k0=k0, thermal=th)
            out.put("gammas", gammas)
            out.put("densities", densities)
            out.put("state", [rho, p])
            out.put("answer", [pc, ec, e, sound(law, mp.mpf(rho), e, mp.mpf(p), law.pressure)])
    for name, fit in (("sly", ("34.384", "3.005", "2.988", "2.851")), ("apr4", ("34.269", "2.830", "3.445", "3.348")), ("h4", ("34.669", "2.909", "2.246", "2.144")), ("ms1", ("34.858", "3.224", "3.033", "1.325"))):
        law = read_fit(*fit)
        for lg in (6.0, 9.0, 12.0, 13.5, 14.4, 14.8, 15.3):
            rho = float(mp.mpf(10) ** lg / DENSITY)
            out.point("fit", fit=name)
            out.put("rho", [rho])
            out.put("answer", law.cold(mp.mpf(rho)))
    t = Table(rng)
    out.point("table", shift=t.SHIFT, cold=t.COLD)
    out.put("axes", [v for a in t.AXES for v in a])
    out.put("nodes", t.rows())
    for n in range(40):
        beyond = 0.15 if n % 4 == 3 else -0.01
        x, y, z = (rng.uniform(a - beyond * (b - a), b + beyond * (b - a)) for a, b, _ in t.AXES)
        rho = float(np.exp(x))
        X, Y, Z = mp.log(mp.mpf(rho)), mp.mpf(y), mp.mpf(z)
        out.point("lookup")
        out.put("place", [rho, y, z])
        out.put("answer", [t.p(X, Y, Z), t.e(X, Y, Z), t.at(2, X, Y, Z), t.at(3, X, Y, Z)])
        out.put("composition", [t.at(c, X, Y, Z) for c in range(5, 10)])
        p, e = float(t.p(X, Y, Z)), float(t.e(X, Y, Z))
        if n % 8 == 7:  # beyond the table's temperatures
            p, e = [(p * 1e-6, -0.019), (p * 1e6, e + 5.0)][n // 8 % 2]
        out.put("by", [p, e])
        out.put("temperatures", [t.temperature(0, X, Z, mp.log(mp.mpf(p))), t.temperature(1, X, Z, mp.log(mp.mpf(e) + mp.mpf(t.SHIFT)))])
        ye, cold = t.equilibrium(X), mp.log(mp.mpf(t.COLD))
        out.put("equilibrium", [ye, t.p(X, cold, ye), t.e(X, cold, ye)])
    for field in (False, True):
        for n in range(40):
            gamma = [4 / 3, 5 / 3, 2.0, 1.4][n % 4]
            rho = 10 ** rng.uniform(-6, 0)
            recovery(out, "gas", rng, Gas(gamma), rho, rho * 10 ** rng.uniform(-4, 1), 10 ** rng.uniform(0.01, 1), field, gamma=gamma, with_field=str(int(field)))
        for n in range(24):
            law, k0, gammas, densities, th = laws[n % 4]
            rho = 10 ** rng.uniform(-5, -2.3)
            p = float(law.cold(mp.mpf(rho))[0]) * (1 + 10 ** rng.uniform(-2, 1))
            recovery(out, "hybrid", rng, law, rho, p, 10 ** rng.uniform(0.01, 0.6), field, number=str(n % 4), with_field=str(int(field)))
        for kind, count in (("warm", 30), ("bound", 12)):
            signs = {}
            for n in range(count):
                ye = rng.uniform(0.06, 0.49)
                law = AtYe(t, ye)
                x = rng.uniform(-15.9, -7) if kind == "warm" else rng.uniform(-15.9, -13.5)
                y = rng.uniform(1.8, 3.9) if kind == "warm" else rng.uniform(-2.9, 0.5)
                W = 10 ** (rng.uniform(0.01, 0.6) if kind == "warm" else rng.uniform(1e-6, 1e-3))
                rho = float(np.exp(x))
                p = float(t.p(mp.log(mp.mpf(rho)), mp.mpf(y), mp.mpf(ye)))
                U = recovery(out, "tabulated", rng, law, rho, p, W, field, kind=kind, ye=ye, with_field=str(int(field)))
                signs[U[4] > 0] = signs.get(U[4] > 0, 0) + 1
            print(kind, "tau > 0:", signs)
    out.close()


if __name__ == "__main__":
    main()
