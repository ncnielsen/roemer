"""Ringing of a hole without spin (M = 1), l = 2: the first two frequencies from Leaver's continued fraction (Proc. R. Soc. A 402, 285, 1985; Regge-Wheeler equation).
A second hand for the number of Berti, Cardoso & Starinets 2009, and the overtone used by ../judge.py's tolerance."""


def fraction(w, l=2, eps=3, n=400):
    rho = -2j * w                                       # units 2M = 1
    f = 0
    for k in range(n, 0, -1):
        alpha = lambda j: j * j + (2 * rho + 2) * j + 2 * rho + 1
        beta = lambda j: -(2 * j * j + (8 * rho + 2) * j + 8 * rho**2 + 4 * rho + l * (l + 1) - eps)
        gamma = k * k + 4 * rho * k + 4 * rho**2 - eps - 1
        f = alpha(k - 1) * gamma / (beta(k) - f)
    return beta(0) - f


def root(w):
    v = w * (1 + 1e-4)
    for _ in range(50):
        a, b = fraction(w), fraction(v)
        if abs(a - b) < 1e-15:
            break
        w, v = v, v - b * (v - w) / (b - a)
    return v


if __name__ == "__main__":
    for guess in (0.37 - 0.09j, 0.35 - 0.27j):
        print(f"{root(guess):.6f}")
