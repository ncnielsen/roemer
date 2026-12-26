"""Reference points of the fluid's flux at a face between cells that differ: reconstruction, Riemann solver, positivity limiter.

Reconstruction of rho, v^i, p, each by itself, from six cell averages, written from the papers that define the schemes:
  mc      van Leer 1977: slope = the smallest of |central difference| and twice the one-sided ones, none at an extremum;
  wenoz   Borges, Carmona, Costa & Don 2008, J. Comput. Phys. 227, 3191 (Mignone, Tzeferacos & Bodo 2010, arXiv:1001.2832, eqs 33 to 35);
  mp5     Suresh & Huynh 1997, J. Comput. Phys. 136, 83 (Mignone et al. 2010, eqs 36 to 41; alpha = 4);
  ppm     Colella & Woodward 1984 as in Mignone, Plewa & Bodo 2005, astro-ph/0505200, appendix B, on equal cells, with the constants of Miller &
          Colella 2002; without contact steepening, limiter over all neighbours and extra viscosity. The flattening of a cell is the paper's
          one-dimensional chi~ of that cell; the paper takes the smallest of the neighbouring cells: that simplification is the solver's own.
          (The paper's shock width is printed with p_(i+1) - p_(i+1) and p_(i+2) - p_(i+2); the second index must be i-1 and i-2.)
The parabola's coefficients are not copied but solved for: the interface value is the derivative of the quartic through the integral of the averages,
and the WENO candidates and their weights, the smoothness indicators and MP5's fifth-order value are made from the averages' definition too.

Riemann solvers: HLLE (Harten, Lax & van Leer 1983; Einfeldt 1988) with the outermost signal speeds of both sides; HLLC of Mignone & Bodo 2005,
astro-ph/0506414, eqs 9 to 18, solved in the orthonormal frame at rest with the slices whose first axis is the face's normal, where the face moves with
beta^a / (lapse sqrt(g^aa)) (White, Stone & Gammie 2016, arXiv:1511.00943). With a magnetic field: HLLE with the bound on the fast speed that
fluid.py explains.
Positivity: Hu, Adams & Shu 2013, J. Comput. Phys. 242, 169, as in Radice, Rezzolla & Galeazzi 2014, sec. 3.2.3: theta F + (1 - theta) F_LF.

A reconstructed state that is no fluid (rho or p not positive, faster than light) has no answer here and is left out: what to do then (the
solver takes the cell's value) no paper defines."""
from fractions import Fraction
import fluid
from common import *

SEED = 20261234
POINTS = 48
F = Fraction


# ---- polynomials with fractions: value, integral and derivative, for the schemes' coefficients
def lin_solve(a, b):
    n = len(b)
    a = [list(map(F, r)) + [F(v)] for r, v in zip(a, b)]
    for c in range(n):
        p = next(r for r in range(c, n) if a[r][c] != 0)
        a[c], a[p] = a[p], a[c]
        a[c] = [x / a[c][c] for x in a[c]]
        for r in range(n):
            if r != c:
                a[r] = [x - a[r][c] * y for x, y in zip(a[r], a[c])]
    return [r[n] for r in a]


def polynomial(cells):
    """For each cell the polynomial (coefficients, centre of cell 0 at 0) whose averages are 1 there and 0 in the others."""
    n = len(cells)
    average = lambda c, k: (F(2 * c + 1, 2) ** (k + 1) - F(2 * c - 1, 2) ** (k + 1)) / (k + 1)
    out = []
    for q in cells:
        out.append(lin_solve([[average(c, k) for k in range(n)] for c in cells], [int(c == q) for c in cells]))
    return out


def at_face(cells):
    """Weights of the averages for the value at the right face (1/2) of cell 0."""
    return [sum(v * F(1, 2) ** k for k, v in enumerate(p)) for p in polynomial(cells)]


def smoothness(cells):
    """The indicator sum_l integral over cell 0 of (d^l q)^2, as a matrix over the averages (Jiang & Shu 1996)."""
    P = polynomial(cells)
    n = len(cells)
    M = [[F(0)] * n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            for l in range(1, n):
                d = []
                for p in (P[i], P[j]):
                    for _ in range(l):
                        p = [k * v for k, v in enumerate(p)][1:]
                    d.append(p)
                for a, x in enumerate(d[0]):
                    for b, y in enumerate(d[1]):
                        k = a + b
                        M[i][j] += x * y * (F(1, 2) ** (k + 1) - F(-1, 2) ** (k + 1)) / (k + 1)
    return M


num = lambda x: mp.mpf(x.numerator) / x.denominator
STENCILS = [[-2, -1, 0], [-1, 0, 1], [0, 1, 2]]
CANDIDATE = [[num(x) for x in at_face(s)] for s in STENCILS]
BETA = [[[num(x) for x in r] for r in smoothness(s)] for s in STENCILS]
FIFTH = at_face([-2, -1, 0, 1, 2])
_c = [at_face(s) for s in STENCILS]
IDEAL = lin_solve([[_c[0][0], 0, 0], [_c[0][1], _c[1][0], 0], [0, 0, _c[2][2]]], [FIFTH[0], FIFTH[1], FIFTH[4]])
IDEAL = [num(x) for x in IDEAL]
FIFTH = [num(x) for x in FIFTH]
FOURTH = [num(x) for x in at_face([-1, 0, 1, 2])]


def weno_z(q):
    val = [sum(w * q[2 + o] for w, o in zip(c, s)) for c, s in zip(CANDIDATE, STENCILS)]
    beta = [sum(m[i][j] * q[2 + s[i]] * q[2 + s[j]] for i in R3 for j in R3) for m, s in zip(BETA, STENCILS)]
    tau, eps = abs(beta[0] - beta[2]), mp.mpf(10) ** -40
    a = [d * (1 + tau / (b + eps)) for d, b in zip(IDEAL, beta)]
    return sum(x * v for x, v in zip(a, val)) / sum(a)


def minmod(*x):
    if all(v > 0 for v in x):
        return min(x)
    return max(x) if all(v < 0 for v in x) else mp.mpf(0)


def mp5(q):
    m2, m1, z, p1, p2 = q
    f = sum(w * v for w, v in zip(FIFTH, q))
    bound = z + minmod(p1 - z, 4 * (z - m1))
    if (f - z) * (f - bound) < 0:
        return f
    d = lambda a, b, c: a - 2 * b + c
    dm, d0, dp = d(m2, m1, z), d(m1, z, p1), d(z, p1, p2)
    right = minmod(4 * d0 - dp, 4 * dp - d0, d0, dp)
    left = minmod(4 * d0 - dm, 4 * dm - d0, d0, dm)
    ul = z + 4 * (z - m1)
    md = (z + p1) / 2 - right / 2
    lc = z + (z - m1) / 2 + mp.mpf(4) / 3 * left
    low = max(min(z, p1, md), min(z, ul, lc))
    high = min(max(z, p1, md), max(z, ul, lc))
    return sorted([low, f, high])[1] if low <= high else f + minmod(low - f, high - f)


def van_leer(a, b, c):
    if (b - a) * (c - b) <= 0:
        return mp.mpf(0)
    s = 1 if c > a else -1
    return s * min(abs(c - a) / 2, 2 * abs(b - a), 2 * abs(c - b))


def ppm(q, chi):
    """Right and left values of the middle cell of five."""
    s = [van_leer(*q[k:k + 3]) for k in R3]
    # the fourth-order value written with the slopes, which are then limited: (q0 + q1)/2 - (s1 - s0)/6; check against the averages' own weights
    if all(s[k] == (q[k + 2] - q[k]) / 2 for k in R3):
        assert abs((q[2] + q[3]) / 2 - (s[2] - s[1]) / 6 - sum(w * v for w, v in zip(FOURTH, q[1:]))) < mp.mpf(10) ** -40
    r, l = (q[2] + q[3]) / 2 - (s[2] - s[1]) / 6, (q[1] + q[2]) / 2 - (s[1] - s[0]) / 6
    r, l = chi * r + (1 - chi) * q[2], chi * l + (1 - chi) * q[2]
    if (l - q[2]) * (q[2] - r) <= 0:
        return q[2], q[2]
    a = (r - l) * (q[2] - (l + r) / 2)
    b = (r - l) ** 2 / 6
    if a > b:
        l = 3 * q[2] - 2 * r
    elif a < -b:
        r = 3 * q[2] - 2 * l
    return r, l


def flattening(p, v0, v1):
    if not v1 < v0:
        return mp.mpf(1)
    clip = lambda x: max(mp.mpf(0), min(mp.mpf(1), x))
    c = lambda s: mp.mpf(s)
    width = abs(p[3] - p[1]) / abs(p[4] - p[0])
    strength = abs(p[3] - p[1]) / min(p[1], p[3])
    return max(clip((c("0.85") - width) / c("0.1")), clip((c("0.75") - strength) / c("0.5")))


def reconstruct(name, w, a):
    """w: six cells of (rho, v^i, p); the states left and right of the face between the third and the fourth."""
    L, R = zeros(5), zeros(5)
    for v in range(5):
        q = [c[v] for c in w]
        if name == "mc":
            L[v] = q[2] + van_leer(*q[1:4]) / 2
            R[v] = q[3] - van_leer(*q[2:5]) / 2
        elif name == "ppm":
            p, u = [c[4] for c in w], [c[1 + a] for c in w]
            L[v] = ppm(q[:5], flattening(p[:5], u[2], u[3]))[0]
            R[v] = ppm(q[1:], flattening(p[1:], u[3], u[4]))[1]
        else:
            one = weno_z if name == "wenoz" else mp5
            L[v], R[v] = one(q[:5]), one(q[:0:-1])
    return L, R


# ---- the flux
class Space:
    def __init__(self, c):
        self.g, self.al, self.be = full3(big(c["g"])), big(c["alpha"])[0], big(c["beta"])
        self.G = fluid.lower4(self.g, self.al, self.be)
        self.GI, _ = inverse(self.G)
        self.gi, det = inverse(self.g)
        self.sg = mp.sqrt(det)

    def densities(self, gamma, w, B):
        U, F, _, _ = fluid.densities(gamma, self.G, self.GI, self.al, self.be, self.al * self.sg, w, B)
        return np.array(U, dtype=object), np.array(F, dtype=object)

    def speeds(self, gamma, w, B, a):
        return fluid.fast_cone(gamma, self.G, self.GI, self.al, self.be, self.al * self.sg, w, B, a)


ZERO = [mp.mpf(0)] * 3


def hlle(s, gamma, L, R, a, BL=ZERO, BR=ZERO):
    (UL, FL), (UR, FR) = s.densities(gamma, L, BL), s.densities(gamma, R, BR)
    l, r = s.speeds(gamma, L, BL, a), s.speeds(gamma, R, BR, a)
    lo, hi = min(l[0], r[0], 0), max(l[1], r[1], 0)
    return (hi * FL[a] - lo * FR[a] + lo * hi * (UR - UL)) / (hi - lo), hi, -lo


def frame(s, a):
    """Orthonormal covectors, the first along the face's normal."""
    rows = []
    for k in [a] + [i for i in R3 if i != a]:
        e = np.array([mp.mpf(int(i == k)) for i in R3], dtype=object)
        for r in rows:
            e = e - (e @ s.gi @ r) * r
        rows.append(e / mp.sqrt(e @ s.gi @ e))
    return rows


def hllc(s, gamma, L, R, a):
    E = frame(s, a)
    face = s.be[a] / (s.al * mp.sqrt(s.gi[a, a]))
    sides = []
    for w in (L, R):
        v = [e @ w[1:4] for e in E]
        W2 = 1 / (1 - sum(x * x for x in v))
        h = 1 + gamma / (gamma - 1) * w[4] / w[0]
        m = [w[0] * h * W2 * x for x in v]
        U = [w[0] * mp.sqrt(W2)] + m + [w[0] * h * W2 - w[4]]
        F = [U[0] * v[0], m[0] * v[0] + w[4], m[1] * v[0], m[2] * v[0], m[0]]
        c2 = gamma * w[4] / (w[0] * h)
        sigma = c2 / (W2 * (1 - c2))
        root = mp.sqrt(sigma * (1 - v[0] ** 2 + sigma))
        sides.append((U, F, v[0], w[4], (v[0] - root) / (1 + sigma), (v[0] + root) / (1 + sigma)))
    lam = min(x[4] for x in sides), max(x[5] for x in sides)
    # from the jump conditions with m* = (E* + p) v: (A + lam p) v = B + p on both sides of the contact, which moves with v and has one pressure p
    # (the preprint prints A - lam p; the condition m* = (E* + p) v, asserted below, needs the plus)
    A = [lam[k] * x[0][4] - x[0][1] for k, x in enumerate(sides)]
    Bb = [x[0][1] * (lam[k] - x[2]) - x[3] for k, x in enumerate(sides)]
    q2, q1, q0 = A[1] * lam[0] - A[0] * lam[1], A[0] + Bb[0] * lam[1] - A[1] - Bb[1] * lam[0], Bb[1] - Bb[0]
    d = mp.sqrt(q1 * q1 - 4 * q2 * q0)
    contact = [x for x in ((-q1 - d) / (2 * q2), (-q1 + d) / (2 * q2)) if lam[0] <= x <= lam[1]]
    assert len(contact) == 1
    contact = contact[0]
    if face <= lam[0]:
        U, F = sides[0][:2]
    elif face >= lam[1]:
        U, F = sides[1][:2]
    else:
        k = 0 if face <= contact else 1
        U0, F0, vn, p = sides[k][:4]
        ps = (A[k] * contact - Bb[k]) / (1 - lam[k] * contact)
        stretch = 1 / (lam[k] - contact)
        U = [U0[0] * (lam[k] - vn) * stretch, (U0[1] * (lam[k] - vn) + ps - p) * stretch, U0[2] * (lam[k] - vn) * stretch, U0[3] * (lam[k] - vn) * stretch,
             (U0[4] * (lam[k] - vn) + ps * contact - p * vn) * stretch]
        assert abs(U[1] - (U[4] + ps) * contact) < mp.mpf(10) ** -30 * abs(U[4])
        F = [f + lam[k] * (x - y) for f, x, y in zip(F0, U, U0)]
    G = [f - face * x for f, x in zip(F, U)]
    c = s.sg * s.al * mp.sqrt(s.gi[a, a])
    S = sum(G[1 + i] * E[i] for i in R3)
    return np.array([c * G[0]] + [c * x for x in S] + [c * (G[4] - G[0])], dtype=object)


def lax_friedrichs(s, gamma, b, c, a):
    (Ub, Fb), (Uc, Fc) = s.densities(gamma, b, ZERO), s.densities(gamma, c, ZERO)
    fastest = max(abs(x) for w in (b, c) for x in s.speeds(gamma, w, ZERO, a))
    return Ub, Uc, (Fb[a] + Fc[a] - fastest * (Uc - Ub)) / 2


def courant(s, gamma, b, c, a, lam):
    """Whether the step is short enough for the limiter's own promise: the Lax-Friedrichs flux leaves both cells a density."""
    Ub, Uc, lf = lax_friedrichs(s, gamma, b, c, a)
    return Ub[0] - 2 * lam * lf[0] > Ub[0] / 100 and Uc[0] + 2 * lam * lf[0] > Uc[0] / 100


def limited(s, gamma, b, c, a, lam, f):
    """The limiter with the cells b, c next to the face and lam = dt/dx. Returns the flux and theta."""
    Ub, Uc, lf = lax_friedrichs(s, gamma, b, c, a)
    theta = mp.mpf(1)
    for U, sign in ((Ub, -1), (Uc, 1)):
        least = mp.mpf(10) ** -13 * U[0]
        whole, safe = U[0] + sign * 2 * lam * f[0], U[0] + sign * 2 * lam * lf[0]
        if whole < least:
            theta = min(theta, max(mp.mpf(0), (safe - least) / (safe - whole)))
    return theta * f + (1 - theta) * lf, theta


def main():
    rng = Random(SEED)
    out = File("jumps.txt", SEED, """The flux through a face between unequal cells.
metric: as in fluid.txt (the same in all cells); cells: rho, v^i, p of six cells in a row along `axis`, the face is between the third and the fourth;
ratio: dt/dx; left_*, right_*: the reconstructed states; hlle_*, hllc_*: the fluxes of sqrt(g) (D, S_i, tau), with `_positive` after the limiter
(only where it changes the flux). magnetised: two states with fields: flux, largest speeds to the right and to the left (positive).""")
    count = {"left out": 0, "limited": 0}
    regions = set()

    def jump(n, mirrored=False):
        kind, a = n % 4, n % 3
        c = fluid.random_point(rng, False, False)
        c["beta"] = abs(c["beta"]) * 3.0 if mirrored else c["beta"] * (0.3 if n % 5 else 3.0)
        s = Space(c)
        gf = np.array(s.g.astype(float))
        gamma = [4 / 3, 5 / 3, 2.0, 1.4][rng.randrange(4)]
        low = np.linalg.inv(np.linalg.cholesky(gf)).T  # v = low u has v_i v^i = |u|^2
        base = np.array([1.0, *rng.uni(-0.3, 0.3, (3,)), 10 ** rng.uniform(-3, 0)])
        jump = np.array([10 ** rng.uniform(-3, 3), *rng.uni(-0.5, 0.5, (3,)), 10 ** rng.uniform(-3, 3)])
        cells = []
        for k in range(6):
            x = (k - 2.5) / 6
            noise = [0.02, 0.05, 0.3, 0.005][kind] * rng.uni(-1, 1, (5,))
            wave = [0.6, 0.0, 0.0, 0.05][kind] * np.array([math_sin(x, q) for q in range(5)])
            r, p = base[0] * (1 + wave[0] + noise[0]), base[4] * (1 + wave[4] + noise[4])
            u = base[1:4] + 0.3 * wave[1:4] + noise[1:4]
            if kind in (1, 3) and k >= 3:
                r, p, u = r * jump[0], p * jump[4], u * 0.4 + jump[1:4] * [1.0, 1.4][kind == 3]
            u = u / max(1.0, np.sqrt(u @ u) / 0.95)
            cells.append(np.array([r, *(low @ u), p]))
        if mirrored:  # the flow to the left, helped by the shift: the limiter's other cell
            cells = [x * [1, -1, -1, -1, 1] for x in reversed(cells)]
        w, gm = [big(x) for x in cells], mp.mpf(gamma)
        lam = rng.uniform(0.35, 0.5) if mirrored else rng.uniform(0.05, 0.5)
        while mirrored and not courant(s, gm, w[2], w[3], a, mp.mpf(lam)):
            lam *= 0.95
        out.point("jump", gamma=gamma, axis=str(a), ratio=lam)
        out.put("metric", np.concatenate([c["g"], np.zeros(6), c["alpha"], c["beta"], np.zeros(30)]))
        out.put("cells", np.concatenate(cells))
        lam = mp.mpf(lam)
        for name in ("mc", "wenoz", "ppm", "mp5"):
            L, R = reconstruct(name, w, a)
            if any(x[0] <= 0 or x[4] <= 0 or x[1:4] @ s.g @ x[1:4] >= mp.mpf("0.9999") for x in (L, R)):
                count["left out"] += 1
                continue
            out.put("left_" + name, L)
            out.put("right_" + name, R)
            for solver, f in (("hlle", hlle(s, gm, L, R, a)[0]), ("hllc", hllc(s, gm, L, R, a))):
                out.put(solver + "_" + name, f)
                g, theta = limited(s, gm, w[2], w[3], a, lam, f)
                if theta < 1:
                    count["limited"] += 1
                    out.put(solver + "_" + name + "_positive", g)

    for n in range(POINTS):
        jump(n)
    for n in range(24):
        c = fluid.random_point(rng, False, False)
        s = Space(c)
        gf = np.array(s.g.astype(float))
        low = np.linalg.inv(np.linalg.cholesky(gf)).T
        gamma, a = [4 / 3, 5 / 3, 2.0][rng.randrange(3)], n % 3
        side = []
        for _ in range(2):
            u, e = rng.uni(-0.55, 0.55, (3,)), rng.nor(1, (3,))
            side.append((np.array([10 ** rng.uniform(-2, 0), *(low @ u), 10 ** rng.uniform(-3, 0)]), low @ e))
        out.point("magnetised", gamma=gamma, axis=str(a))
        out.put("metric", np.concatenate([c["g"], np.zeros(6), c["alpha"], c["beta"], np.zeros(30)]))
        out.put("states", np.concatenate([x[0] for x in side]))
        out.put("fields", np.concatenate([x[1] for x in side]))
        f, right, left = hlle(s, mp.mpf(gamma), big(side[0][0]), big(side[1][0]), a, big(side[0][1]), big(side[1][1]))
        out.put("flux", f)
        out.put("speeds", [right, left])
    for n in range(1, 24, 2):
        jump(n, mirrored=True)
    out.close()
    print(count)


def math_sin(x, q):
    return float(np.sin(3 * x + 1.7 * q))


if __name__ == "__main__":
    main()
