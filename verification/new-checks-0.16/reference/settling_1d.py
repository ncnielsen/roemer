"""How the scalar on the horizon of a hole without spin (mass 1) settles: Box phi = -G in ingoing Kerr-Schild time, G = 48/r^6, phi = dphi/dt = 0 at t = 0.
One dimension, fourth order, written for this check and not from the solver. Prints t and phi(2M)/(11/6) - 1 in per cent, for two spacings.
The outer end lies at 260M: nothing from it reaches the horizon before the end of the run at 160M that is counted."""
import numpy as np


def run(h, outer=260.0, t_end=160.0, r0=1.6, every=20.0):
    r = np.arange(r0, outer, h)
    two = 2 / r
    source = 48 / r**4
    phi, pi = np.zeros(len(r)), np.zeros(len(r))        # pi = r^2 [(1 + 2/r) dphi/dt - (2/r) dphi/dr]

    def d(u):
        o = np.empty_like(u)
        o[2:-2] = (-u[4:] + 8 * u[3:-1] - 8 * u[1:-3] + u[:-4]) / (12 * h)
        o[0] = (-25 * u[0] + 48 * u[1] - 36 * u[2] + 16 * u[3] - 3 * u[4]) / (12 * h)
        o[1] = (-3 * u[0] - 10 * u[1] + 18 * u[2] - 6 * u[3] + u[4]) / (12 * h)
        o[-1] = (25 * u[-1] - 48 * u[-2] + 36 * u[-3] - 16 * u[-4] + 3 * u[-5]) / (12 * h)
        o[-2] = (3 * u[-1] + 10 * u[-2] - 18 * u[-3] + 6 * u[-4] - u[-5]) / (12 * h)
        return o

    def damp(u):
        o = np.zeros_like(u)
        o[3:-3] = 0.3 / (64 * h) * (u[6:] - 6 * u[5:-1] + 15 * u[4:-2] - 20 * u[3:-3] + 15 * u[2:-4] - 6 * u[1:-5] + u[:-6])
        return o

    def rhs(phi, pi):
        slope = d(phi)
        rate = (pi / r**2 + two * slope) / (1 + two)
        return rate + damp(phi), d(r**2 * (two * rate + (1 - two) * slope)) + source + damp(pi)

    dt, horizon, rows = 0.4 * h, int(round((2 - r0) / h)), []
    for step in range(1, int(round(t_end / dt)) + 1):
        a = rhs(phi, pi)
        b = rhs(phi + dt / 2 * a[0], pi + dt / 2 * a[1])
        c = rhs(phi + dt / 2 * b[0], pi + dt / 2 * b[1])
        e = rhs(phi + dt * c[0], pi + dt * c[1])
        phi = phi + dt / 6 * (a[0] + 2 * b[0] + 2 * c[0] + e[0])
        pi = pi + dt / 6 * (a[1] + 2 * b[1] + 2 * c[1] + e[1])
        if step % int(round(every / dt)) == 0:
            rows.append((step * dt, 100 * (phi[horizon] / (11 / 6) - 1)))
    return rows


if __name__ == "__main__":
    for (t, coarse), (_, fine) in zip(run(0.05), run(0.025)):
        print(f"{t:.0f} {coarse:+.4f} {fine:+.4f}")
