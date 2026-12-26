"""Linear lapse sector in flat space, spherical symmetry replaced by a plane wave on a line (normal incidence, large radius):
harmonic slicing d_t a = -K, d_t K = -d_x^2 a (speed 1), or 1+log d_t a = -2 K (speed sqrt 2).
4th-order differences, RK4, three-cell band as in z4c_grid.rs: speed c_a on the lapse, 1 on Khat; plain or NewRad (power p, r large)."""
import sys; sys.path.insert(0, "<SCRATCH>/areas/spacetime/py")
import numpy as np
def run(harmonic, ca, ck, newrad, n=801, L=40.0, R0=1000.0, T=60.0, ko=0.1, p=4.0):
    h = L / (n - 1); x = np.arange(n) * h; r = R0 + x
    c = 1.0 if harmonic else np.sqrt(2.0); f = 1.0 if harmonic else 2.0
    g = np.exp(-((x - 25.0) / 2.0) ** 2); dg = -2 * (x - 25.0) / 4.0 * g
    a = 1e-3 * g; K = c / f * 1e-3 * dg      # right-going: a = g(x - c t), d_t a = -c g' = -f K
    def d1(u):
        d = np.zeros(n); d[2:-2] = (-u[4:] + 8 * u[3:-1] - 8 * u[1:-3] + u[:-4]) / (12 * h)
        d[-1] = -(-25 * u[-1] + 48 * u[-2] - 36 * u[-3] + 16 * u[-4] - 3 * u[-5]) / (12 * h)
        d[-2] = -(-3 * u[-1] - 10 * u[-2] + 18 * u[-3] - 6 * u[-4] + u[-5]) / (12 * h)
        return d
    def rhs(y):
        a, K = y; ra = np.zeros(n); rK = np.zeros(n)
        ra[3:-3] = -f * K[3:-3]
        rK[3:-3] = -(-a[5:-1] + 16 * a[4:-2] - 30 * a[3:-3] + 16 * a[2:-4] - a[1:-5]) / (12 * h * h)
        for u, q in ((a, ra), (K, rK)):
            q[3:-3] += ko / (64 * h) * (u[6:] - 6 * u[5:-1] + 15 * u[4:-2] - 20 * u[3:-3] + 15 * u[2:-4] - 6 * u[1:-5] + u[:-6])
        for u, q, v in ((a, ra, ca), (K, rK, ck)):
            s = -v * (d1(u) + u / r)
            k = q[-4] - s[-4] if newrad else 0.0
            q[-3:] = s[-3:] + (k * (r[-4] / r[-3:]) ** p if newrad else 0.0)
        return np.array([ra, rK])
    y = np.array([a, K]); dt = 0.25 * h
    for _ in range(int(round(T / c / dt)) if False else int(round((15.0 + 20.0) / c / dt))):
        k1 = rhs(y); k2 = rhs(y + dt / 2 * k1); k3 = rhs(y + dt / 2 * k2); k4 = rhs(y + dt * k3)
        y = y + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    return np.abs(y[0][: int(0.95 * n)]).max() / 1e-3
for harm in (True, False):
    for nr in (False, True):
        print(("harmonic slicing" if harm else "1+log"), "NewRad" if nr else "plain ", "reflected lapse amplitude: speed sqrt2 on lapse (the code) %.4f" % run(harm, np.sqrt(2), 1.0, nr), "| speed 1 on lapse %.4f" % run(harm, 1.0, 1.0, nr))
