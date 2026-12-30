"""A star at rest, p = K rho^Gamma, by the Tolman-Oppenheimer-Volkoff equations: its mass and areal radius."""
import math


def star(k, gamma, rho_c, h=2e-3):
    """(mass, areal radius), by Runge-Kutta steps of fourth order in the areal radius."""
    def rate(r, m, p):
        if p <= 0:
            return 0.0, 0.0
        e = (p / k) ** (1 / gamma) + p / (gamma - 1)
        return 4 * math.pi * r * r * e, -(e + p) * (m + 4 * math.pi * r ** 3 * p) / (r * (r - 2 * m))

    p = k * rho_c ** gamma
    e = rho_c + p / (gamma - 1)
    r, m = h, 4 / 3 * math.pi * h ** 3 * e
    while True:
        a = rate(r, m, p)
        b = rate(r + h / 2, m + h / 2 * a[0], p + h / 2 * a[1])
        c = rate(r + h / 2, m + h / 2 * b[0], p + h / 2 * b[1])
        d = rate(r + h, m + h * c[0], p + h * c[1])
        dm, dp = (h / 6 * (a[i] + 2 * b[i] + 2 * c[i] + d[i]) for i in (0, 1))
        if p + dp <= 1e-12 * k * rho_c ** gamma:
            return m, r
        r, m, p = r + h, m + dm, p + dp
