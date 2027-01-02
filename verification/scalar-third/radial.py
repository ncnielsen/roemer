"""The field at the horizon against time, without spin, from the radial equation alone.

    python3 radial.py [R1 R2]
Kerr-Schild time, M = 1, a = 0, start from zero, zone r1 to r2.  With h = 2/r:
(1 + h) dp/dt = (4 p' + 2 p/r)/r + ((r^2 - 2 r) phi')'/r^2 + W G.
The slope q = phi' is a variable of its own, dq/dt = p', so only first differences
occur.  Fourth-order differences on 1 < r < 160; nothing enters at r = 1, and the far
end cannot be felt at r = 2 before 300 M.  numpy only.  Gives phi/lambda.
"""
import sys
import numpy as np


def radial(dr, tend=100.8, every=1.6, r1=1.3, r2=1.7):
    g = 3
    n = round(159 / dr) + 1
    r = 1 + dr * (np.arange(n + 2 * g) - g)
    ri = r[g:-g]
    s = np.clip((ri - r1) / (r2 - r1), 0, 1)
    src = 48 / ri**6 * s**3 * (10 - 15 * s + 6 * s * s)
    u = np.zeros((3, n + 2 * g))      # phi, p, q

    def rate(u):
        for m in range(g):      # continue both ends with a cubic
            i = g - 1 - m
            u[:, i] = 4 * u[:, i+1] - 6 * u[:, i+2] + 4 * u[:, i+3] - u[:, i+4]
            i = n + g + m
            u[:, i] = 4 * u[:, i-1] - 6 * u[:, i-2] + 4 * u[:, i-3] - u[:, i-4]
        d = (8 * (u[:, 4:-2] - u[:, 2:-4]) - (u[:, 5:-1] - u[:, 1:-5])) / (12 * dr)
        k = np.zeros_like(u)
        p = u[1, g:-g]
        k[0, g:-g] = p
        k[1, g:-g] = ((4 * d[1] + 2 * p / ri) / ri + (1 - 2 / ri) * d[2]
                      + 2 * (ri - 1) / ri**2 * u[2, g:-g] + src) / (1 + 2 / ri)
        k[2, g:-g] = d[1]
        k[:, g:-g] += 0.5 / (64 * dr) * (u[:, 6:] + u[:, :-6] - 6 * (u[:, 5:-1] + u[:, 1:-5])
                                         + 15 * (u[:, 4:-2] + u[:, 2:-4]) - 20 * u[:, 3:-3])
        return k

    dt = dr / 4
    at = g + round(1 / dr)
    rows = []
    for step in range(1, round(tend / dt) + 1):
        k1 = rate(u)
        k2 = rate(u + dt / 2 * k1)
        k3 = rate(u + dt / 2 * k2)
        k4 = rate(u + dt * k3)
        u = u + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        if step % round(every / dt) == 0:
            rows.append((step * dt, u[0, at]))
    return np.array(rows)


if __name__ == "__main__":
    zone = dict(zip(("r1", "r2"), map(float, sys.argv[1:])))
    a, b = radial(0.05, **zone), radial(0.025, **zone)
    for (t, v), (_, w) in zip(a, b):
        print(f"{t:8.3f} {w:.8f}  change from twice the spacing {w - v:+.1e}"
              f"  against 11/6 {100 * (w / (11 / 6) - 1):+.4f} %")
