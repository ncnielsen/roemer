"""Reference points of what a grid does to its fields: differences along the axes (centred, lopsided along the shift, one-sided at an edge
or an excised region), dissipation, and the conditions at the outer edge.

Every weight is found here from what defines it: the weights of a derivative on given points are the ones exact for every power the points can
resolve (Fornberg 1988, Math. Comp. 51, 699), solved for in fractions; fourth order takes the five nearest points for a first derivative and,
where the points are not centred, six for a second. Along the shift the five points are shifted by one towards where beta points
(d_t u = beta d_x u brings information from there; Bruegmann et al. 2008, gr-qc/0610128, sec. III). Dissipation: Kreiss & Oliger 1973 as in Alcubierre's
book (2008, chapter 9): (-1)^(r-1) sigma h^(2r-1)/2^(2r) (D+)^r (D-)^r u with r = 3. The radiative condition, d_t u = -v [x^i d_i u/r + (u - u0)/r],
and its extension by the rate inside, d_t u = (that) + (rest at the nearest interior point) (r_int/r)^p, are Alcubierre et al. 2003,
gr-qc/0206072, sec. V (eqs 32 to 36). The second-order generalized harmonic system's extra term for a shift, (beta^i)^2 h^4 (D+D-)^3 u/12, is
Calabrese's (2004, gr-qc/0410062) in the form the solver's documentation gives.

The fields are noise: at point p, field f a multiple of 2^-19 in [-1, 1) from an integer hash that the tests repeat, so that every
point of a stencil counts and nothing of the grid needs storing."""
from fractions import Fraction
from common import *

SEED = 20261233
H = mp.mpf(1) / 4
M32 = 2 ** 32


def noise(k):
    s = (k + SEED) * 2654435761 % M32
    s ^= s >> 15
    s = s * 2246822519 % M32
    s ^= s >> 13
    return mp.mpf((s & 0xFFFFF) - 524288) / 524288


def solve(a, b):
    n = len(b)
    a = [row + [v] for row, v in zip(a, b)]
    for c in range(n):
        p = next(r for r in range(c, n) if a[r][c] != 0)
        a[c], a[p] = a[p], a[c]
        a[c] = [x / a[c][c] for x in a[c]]
        for r in range(n):
            if r != c:
                a[r] = [x - a[r][c] * y for x, y in zip(a[r], a[c])]
    return [row[n] for row in a]


def weights(offsets, order):
    """The weights of the derivative of this order at 0, spacing 1, from the values at the offsets."""
    fact = [1, 1, 2][order]
    w = solve([[Fraction(o) ** p for o in offsets] for p in range(len(offsets))], [Fraction(fact if p == order else 0) for p in range(len(offsets))])
    return [(o, mp.mpf(v.numerator) / v.denominator) for o, v in zip(offsets, w)]


def window(left, right, order):
    """Fourth order from `left` and `right` available points (3: enough)."""
    if left >= 2 and right >= 2:
        return weights(range(-2, 3), order)
    points = 5 if order == 1 else 6
    if left <= right:
        return weights(range(-left, points - left), order)
    return weights(range(right - points + 1, right + 1), order)


def sixth():
    """(D+ D-)^3 on unit spacing"""
    w = {0: 1}
    for _ in range(3):
        n = {}
        for o, v in w.items():
            for d, c in ((-1, 1), (0, -2), (1, 1)):
                n[o + d] = n.get(o + d, 0) + c * v
        w = n
    return w


SIXTH = sixth()


class Grid:
    """n^3 points of nf fields: base + amplitude * noise; `available(index)` says whether a point holds data."""

    def __init__(self, n, base, amp, periodic=False, available=None):
        self.n, self.base, self.amp, self.periodic, self.nf = n, [mp.mpf(b) for b in base], [mp.mpf(a) for a in amp], periodic, len(base)
        self.available = available

    def u(self, i, f):
        n = self.n
        i = [k % n for k in i] if self.periodic else i
        assert all(0 <= k < n for k in i) and (self.available is None or self.available(i))
        return self.base[f] + self.amp[f] * noise(((i[0] * n + i[1]) * n + i[2]) * self.nf + f) if self.amp[f] else self.base[f]

    def sides(self, i, a):
        if self.periodic:
            return 3, 3
        out = []
        for d in (-1, 1):
            c = 0
            while c < 3:
                j = list(i)
                j[a] += d * (c + 1)
                if not 0 <= j[a] < self.n or (self.available and not self.available(j)):
                    break
                c += 1
            out.append(c)
        return out

    def along(self, i, a, w, g):
        s = mp.mpf(0)
        for o, v in w:
            j = list(i)
            j[a] += o
            s += v * g(j)
        return s

    def d1(self, i, a, f):
        return self.along(i, a, window(*self.sides(i, a), 1), lambda j: self.u(j, f)) / H

    def d2(self, i, a, b, f):
        if a == b:
            return self.along(i, a, window(*self.sides(i, a), 2), lambda j: self.u(j, f)) / H ** 2
        return self.along(i, a, window(*self.sides(i, a), 1), lambda j: self.d1(j, b, f)) / H

    def lopsided(self, i, a, beta, f):
        s = 1 if beta > 0 else -1
        return beta * self.along(i, a, weights(range(-2 + s, 3 + s), 1), lambda j: self.u(j, f)) / H

    def sixth(self, i, a, f):
        return self.along(i, a, SIXTH.items(), lambda j: self.u(j, f))

    def radius(self, i):
        x = [(mp.mpf(k) - mp.mpf(self.n - 1) / 2) * H for k in i]
        return x, mp.sqrt(sum(c * c for c in x))

    def radiative(self, i, f, u0, v):
        x, r = self.radius(i)
        return -v * (sum(x[a] / r * self.d1(i, a, f) for a in R3) + (self.u(i, f) - u0) / r)


AMP = mp.mpf(1) / 16
FLAT = [1, 1, 0, 0, 1, 0, 1, 0] + [0] * 6 + [0] + [0] * 3 + [1] + [0] * 3  # chi, gt, Khat, At, Theta, Gamma, lapse, shift
PROBE = 9  # fields of a matter that hands its derivatives back
LAPSE, SHIFT = 18, 19
index = lambda i: "%d,%d,%d" % tuple(i)


def z4(out):
    n = 8
    points = [(0, 0, 0), (7, 3, 1), (4, 4, 4), (2, 7, 5)]
    base, amp = FLAT + [0] * PROBE, [AMP] * (22 + PROBE)
    for m in range(8):
        beta = [mp.mpf(float(b)) * (1 if m >> a & 1 else -1) for a, b in enumerate((0.3, 0.45, 0.2))]
        g = Grid(n, base[:SHIFT] + beta + base[22:], amp[:SHIFT] + [0] * 3 + amp[22:], True)
        for i in points:
            out.point("advection", at=index(i))
            out.put("beta", beta)
            out.put("rates", [sum(g.lopsided(i, a, beta[a], f) for a in R3) for f in range(22)])
    g = Grid(n, base, amp, True)
    for i in points:
        six = [[g.sixth(i, a, f) for a in R3] for f in range(22 + PROBE)]
        for sigma, by_shift, root in ((0.3, 0.0, 0), (0.3, 0.7, 0), (0.2, 0.0, 1), (0.2, 0.5, 1)):
            out.point("dissipation", at=index(i), sigma=sigma, by_shift=by_shift, root=str(root))
            weight = mp.sqrt(g.u(i, 0)) if root else mp.mpf(1)
            s = [(mp.mpf(sigma) + mp.mpf(by_shift) * abs(g.u(i, SHIFT + a))) * weight / (64 * H) for a in R3]
            out.put("rates", [sum(s[a] * six[f][a] for a in R3) for f in range(22 + PROBE)])
        out.point("matter", at=index(i))
        out.put("derivatives", [g.d1(i, a, 22 + f) for a in R3 for f in range(3)])
    delta = lambda i, j: 1 if i == j else 0
    only = lambda keep: [AMP if f in keep else 0 for f in range(22 + PROBE)]
    g = Grid(n, base, only([LAPSE]), True)
    for i in points:  # flat space at rest, a lapse of noise: d_t K_ij = -d_i d_j a
        dd = {(a, b): g.d2(i, a, b, LAPSE) for a, b in S6}
        lap = sum(dd[a, a] for a in R3)
        out.point("lapse", at=index(i))
        out.put("rates", [0] * 7 + [-lap] + [-dd[a, b] + delta(a, b) * lap / 3 for a, b in S6] + [0] * 8)
    g = Grid(n, base, only([SHIFT, SHIFT + 1, SHIFT + 2]), True)
    for i in points:  # flat space, a shift of noise: the Lie derivative of the metric in chi, gt and G^i, and b^k d_k b^i
        d = [[g.d1(i, a, SHIFT + c) for c in R3] for a in R3]
        dd = [{(a, b): g.d2(i, a, b, SHIFT + c) for a, b in S6} for c in R3]
        at = lambda c, a, b: dd[c][min(a, b), max(a, b)]
        div = sum(d[a][a] for a in R3)
        out.point("shift", at=index(i))
        out.put("rates", [-2 * div / 3] + [d[a][b] + d[b][a] - delta(a, b) * 2 * div / 3 for a, b in S6] + [0] * 8
                + [sum(at(c, a, a) for a in R3) + sum(at(a, c, a) for a in R3) / 3 for c in R3] + [0]
                + [sum(g.lopsided(i, a, g.u(i, SHIFT + a), SHIFT + c) for a in R3) for c in R3])


def edge(out, name, n, base, speeds, band):
    g = Grid(n, base, [AMP] * len(base))
    for i in band:
        near = [min(max(k, 3), n - 4) for k in i]
        out.point(name, at=index(i), inside=index(near), ratio=g.radius(near)[1] / g.radius(i)[1])
        out.put("condition", [g.radiative(i, f, mp.mpf(u), v) for f, (u, v) in enumerate(zip(base, speeds))])
        out.put("condition_inside", [g.radiative(near, f, mp.mpf(u), v) for f, (u, v) in enumerate(zip(base, speeds))])


def harmonic(out):
    n, nf = 11, 24
    base = [-1, 0, 0, 0, 1, 0, 0, 1, 0, 1] + [0] * 14
    g = Grid(n, base, [AMP] * nf, True)
    for i in [(0, 0, 0), (10, 4, 1), (5, 5, 5)]:
        out.point("harmonic", at=index(i))
        out.put("d1", [g.d1(i, a, f) for a in R3 for f in range(nf)])
        out.put("d2", [g.d2(i, a, b, f) for a, b in S6 for f in range(10)])
        six = [[g.sixth(i, a, f) for a in R3] for f in range(nf)]
        out.put("dissipation", [sum(six[f]) / (64 * H) if f < 20 else 0 for f in range(nf)])  # sigma = 1; the metric and Q
        p = full4(np.array([g.u(i, f) for f in range(10)], dtype=object))
        gi, _ = inverse(p[1:, 1:])
        beta = gi @ p[0, 1:]
        out.put("shift_term", [0] * 10 + [sum(beta[a] ** 2 * six[f][a] for a in R3) / (12 * H ** 2) for f in range(10)] + [0] * 4)
    band = [(0, 5, 5), (1, 5, 4), (2, 2, 6), (0, 0, 0), (10, 10, 10), (10, 1, 5), (5, 6, 9), (0, 10, 2)]
    edge(out, "harmonic_edge", n, base, [mp.mpf(1)] * nf, band)
    # an excised ball: no point in it is read
    n, radius = 21, mp.mpf(0.8)
    centre = [mp.mpf(0.05), mp.mpf(-0.1), mp.mpf(0.02)]

    def available(i):
        return sum(((mp.mpf(k) - mp.mpf(n - 1) / 2) * H - c) ** 2 for k, c in zip(i, centre)) >= radius ** 2

    g = Grid(n, base, [AMP] * nf, available=available)
    seen = {}
    for i in np.ndindex(11, 11, 11):
        i = [k + 5 for k in i]
        if available(i):
            seen.setdefault(tuple(tuple(g.sides(i, a)) for a in R3), i)
    seen.pop(((3, 3),) * 3)
    kinds = sorted(seen.items(), key=lambda kv: (sum(map(sum, kv[0])), kv[1]))
    for sides, i in kinds[:: max(1, len(kinds) // 16)]:
        out.point("excised", at=index(i), n=str(n), radius=0.8, x=0.05, y=-0.1, z=0.02)
        out.put("sides", [k for s in sides for k in s])
        out.put("d1", [g.d1(i, a, f) for a in R3 for f in (0, 4, 13)])
        out.put("d2", [g.d2(i, a, b, f) for a, b in S6 for f in (0, 4)])


def main():
    out = File("operators.txt", SEED, """Differences, dissipation and outer edges on small grids of noise (operators.py), spacing 1/4.
at: the point's indices; rates: d_t of the 22 fields of z4.txt (and of 9 fields of matter); d1, d2: by axis (pair), then field.
advection: the rates with the shift beta less those without; dissipation: with strength sigma + by_shift |beta^i| (times sqrt chi: root)
less those without; lapse, shift: the rates of flat space with that field noise; edge: the radiative condition at a point of the outer
band and at the interior point nearest to it, and the ratio of their radii.""")
    z4(out)
    band = [(0, 4, 4), (1, 4, 3), (2, 2, 5), (0, 0, 0), (8, 8, 8), (8, 1, 4), (4, 4, 7), (0, 8, 2)]
    speeds = [mp.mpf(1)] * (22 + PROBE)
    speeds[LAPSE] = mp.sqrt(2)  # sqrt(2/a) at a = 1 for 1+log slicing (Alcubierre et al. 2003, sec. V)
    edge(out, "edge", 9, FLAT + [0] * PROBE, speeds, band)
    speeds[LAPSE] = mp.mpf(1)  # sqrt(f) with f = 1: harmonic slicing (Bona et al. 1995, gr-qc/9412071)
    edge(out, "edge_harmonic_slicing", 9, FLAT + [0] * PROBE, speeds, band[:1] + band[3:4])
    harmonic(out)
    out.close()


if __name__ == "__main__":
    main()
