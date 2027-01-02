"""How much of a static disturbance inside the horizon reaches it, by grid waves alone.

    python3 leak.py
Frozen coefficients along the axis of the spin (h2 = 2 r/(r^2 + a^2)), no
lower-order terms.  A disturbance that does not depend on time continues outwards
as z^n, where z is a root of the scheme's static polynomial.  The equation itself
has the double root z = 1.  Every other root with |z| < 1 is a wave of the grid
that carries error outwards.  Printed: the product of the slowest |z| over the
points from a start to the horizon, i.e. the part of the error that arrives.
Then the largest growth in one step (RK4, step h/4) over sampled waves in three
dimensions, for form q: 0 means stable.
"""
import numpy as np


def op(pairs):
    v = np.zeros(17)
    for o, w in pairs:
        v[8 + o] += w
    return v


D14 = op([(-2, 1 / 12), (-1, -2 / 3), (1, 2 / 3), (2, -1 / 12)])
D24 = op([(-2, -1 / 12), (-1, 4 / 3), (0, -5 / 2), (1, 4 / 3), (2, -1 / 12)])
D16 = op([(-3, -1 / 60), (-2, 3 / 20), (-1, -3 / 4), (1, 3 / 4), (2, -3 / 20), (3, 1 / 60)])
D26 = op([(-3, 1 / 90), (-2, -3 / 20), (-1, 3 / 2), (0, -49 / 18), (1, 3 / 2), (2, -3 / 20),
          (3, 1 / 90)])
LOP = op([(-1, -1 / 4), (0, -5 / 6), (1, 3 / 2), (2, -1 / 2), (3, 1 / 12)])
ONE = op([(0, -25 / 12), (1, 4), (2, -3), (3, 4 / 3), (4, -1 / 4)])
S6 = op([(-3, 1), (-2, -6), (-1, 15), (0, -20), (1, 15), (2, -6), (3, 1)])
UP5 = D16 + S6 / 60


# form q: differences for the shift, second and first differences for the rest
FORMS = {"q4": (D14, D24, D14), "q4up": (LOP, D24, D14), "q4one": (ONE, D24, D14),
         "q6": (D16, D26, D16), "q6up": (UP5, D26, D16)}


def mul(a, b):
    return np.convolve(a, b)[8:25]


def slowest(scheme, h2, sigma):
    A = 1 / (1 + h2)
    beta = A * h2
    dis = sigma / 64 * S6
    if scheme == "p4":                  # the brief's form, with its shift term
        poly = (-2 * beta * mul(D14, dis) + A * (1 - h2) * D24 + beta**2 * S6 / 12 - mul(dis, dis))
    else:
        adv, second, first = FORMS[scheme]
        b = beta * adv + dis
        poly = A * A * second - mul(b, b)
    nz = np.nonzero(abs(poly) > 1e-14)[0]
    z = np.roots(poly[nz[0]:nz[-1] + 1][::-1])
    z = z[np.argsort(abs(z - 1))][2:]   # without the equation's own double root
    return abs(z[abs(z) < 1 - 1e-12]).max()


def arrives(scheme, start, a, h, sigma_in, sigma_out=0.5):
    rp = 1 + np.sqrt(1 - a * a)
    total = 0.0
    for r in np.arange(rp - 0.5 * h, start, -h):
        s = np.clip((rp - r) / (0.1 * rp), 0, 1)
        sig = sigma_out + (sigma_in - sigma_out) * s**3 * (10 - 15 * s + 6 * s * s)
        total += np.log(slowest(scheme, 2 * r / (r * r + a * a), sig))
    return np.exp(total)


def growth(scheme, h2, sigma, n=40000):
    rng = np.random.default_rng(1)
    th = rng.uniform(-np.pi, np.pi, (3, n))
    th[:, :n // 4] = np.round(th[:, :n // 4] / np.pi * 4) * np.pi / 4
    th[:, n // 4:n // 2] *= 0.3
    l = abs(rng.normal(size=(3, n)))
    l[1:, ::5] = 0                      # also along an axis and a diagonal
    l[2, 1::5] = 0
    l[1, 1::5] = l[0, 1::5]
    l /= np.linalg.norm(l, axis=0)
    adv, second, first = FORMS[scheme]

    def symbol(v, t):
        return sum(v[i] * np.exp(1j * (i - 8) * t) for i in range(17) if v[i])
    A = 1 / (1 + h2)
    b = A * h2
    k = [symbol(first, t) for t in th]
    shift = sum(b * l[i] * symbol(adv, th[i]) + sigma / 64 * symbol(S6, th[i]) for i in range(3))
    space = sum((1 - b * l[i]**2) * symbol(second, th[i]) for i in range(3)) - 2 * b * (
        l[0] * l[1] * k[0] * k[1] + l[0] * l[2] * k[0] * k[2] + l[1] * l[2] * k[1] * k[2])
    root = np.sqrt((A * space).astype(complex))
    z = np.concatenate([shift + root, shift - root]) / 4
    return max(0.0, abs(1 + z + z**2 / 2 + z**3 / 6 + z**4 / 24).max() - 1)


if __name__ == "__main__":
    a = 0.6
    print("part that arrives at the horizon, a = 0.6, from r = 0.9 (cut-out), 1.2 and 1.5 (zones)")
    for h in (0.1, 1 / 15):
        print(f"h = {h:.4f}")
        for scheme in ("p4", "q4", "q4up", "q4one", "q6", "q6up"):
            for sig in (0.5, 1.0, 2.0):
                print(f"  {scheme:5s} dissipation inside {sig:3.1f}: "
                      + "  ".join(f"{arrives(scheme, s, a, h, sig):8.1e}" for s in (0.9, 1.2, 1.5)))
    print("largest growth in a step, dissipation 0.5, 2H = 0.5, 1, 2, 2.7")
    for scheme in FORMS:
        print(f"  {scheme:5s} " + "  ".join(f"{growth(scheme, v, 0.5):8.1e}"
                                            for v in (0.5, 1, 2, 2.7)))
