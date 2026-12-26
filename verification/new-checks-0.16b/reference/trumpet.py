"""The stationary 1+log slice of a hole of mass 1 (Hannam et al. 2008, arXiv:0804.0628, Eqs. for alpha and C(n) with n = 2), solved again:
throat, lapse and trace of the extrinsic curvature on the horizon. The paper prints 1.31241, 0.376179 and 0.066811."""
import math

C2 = (3 + math.sqrt(10)) ** 3 * math.exp(3 - math.sqrt(10)) / 128


def bisect(f, a, b):
    fa = f(a)
    for _ in range(200):
        m = 0.5 * (a + b)
        if (f(m) > 0) == (fa > 0):
            a = m
        else:
            b = m
    return 0.5 * (a + b)


CRITICAL = math.sqrt((math.sqrt(40) - 6) / (math.sqrt(40) + 6))      # the lapse where the two branches of the solution cross


def quartic(alpha, R):
    """alpha^2 = 1 - 2/R + C^2 e^alpha / R^4, times R^4."""
    return (1 - alpha**2) * R**4 - 2 * R**3 + C2 * math.exp(alpha)


def radius(alpha):
    """The areal radius with this lapse: below the crossing the smaller root, above it the larger one."""
    turn = 1.5 / (1 - alpha**2)
    return bisect(lambda R: quartic(alpha, R), 1.0, turn) if alpha < CRITICAL else bisect(lambda R: quartic(alpha, R), turn, 2.0 / (1 - alpha**2))


def lapse(R):
    return bisect(lambda a: radius(a) - R, 0.0, 0.999)


if __name__ == "__main__":
    h = 1e-4
    a = lapse(2.0)
    slope = (lapse(2 + h) - lapse(2 - h)) / (2 * h)
    # stationary 1+log: beta alpha' = 2 alpha K, beta = alpha sqrt(alpha^2 - 1 + 2/R)
    print(f"throat {radius(0.0):.6f}")
    print(f"lapse on the horizon {a:.6f}")
    print(f"K on the horizon {a * slope / 2:.6f}")
