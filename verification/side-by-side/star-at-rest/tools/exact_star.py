"""Both codes' star at t = 0 against an accurate solution (integrated in the enthalpy, relative tolerance 1e-13).

    exact_star.py OURS.snap THEIR_FOLDER H HALF
"""
import sys
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import interp1d
import compare

K, RC = 100.0, 1.28e-3


def f(log_h, y):
    r, m, _ = y
    rho = max((np.exp(log_h) - 1) / (2 * K), 0.0)
    p = K * rho**2
    d = -(m + 4 * np.pi * r**3 * p) / (r * (r - 2 * m))
    return [1 / d, 4 * np.pi * r * r * (rho + p) / d, ((1 - 2 * m / r) ** -0.5 - 1) / r / d]


r0, p0 = 1e-4, K * RC**2
e0 = RC + p0
start = np.log(1 + 2 * K * RC) - 2 * np.pi * (p0 + e0 / 3) * r0**2
s = solve_ivp(f, (start, 0), [r0, 4 * np.pi * e0 * r0**3 / 3, 0], method="DOP853", rtol=1e-13, atol=1e-16, dense_output=True)
R, M, L = s.y[:, -1]
iso = (np.sqrt(R * R - 2 * M * R) + R - M) / 2
print(f"exact: M = {M:.8f}, areal radius {R:.7f}, isotropic {iso:.7f}")
g = np.concatenate([np.linspace(start, 1e-3, 20000), np.linspace(1e-3, 0, 20001)[1:]])
y = s.sol(g)
log_h = interp1d(iso / (R * np.exp(L)) * y[0] * np.exp(y[2]), g, kind="cubic", bounds_error=False, fill_value=(start, 0))
h, half = float(sys.argv[3]), float(sys.argv[4])
m = round(half / h)
x = (np.arange(m) + 0.5) * h
r = np.sqrt(x[:, None, None] ** 2 + x[None, :, None] ** 2 + x**2)
H = log_h(r)
rho = (np.exp(H) - 1) / (2 * K)
alpha = np.where(r < iso, np.sqrt(1 - 2 * M / R) * np.exp(-H), (1 - M / 2 / r) / (1 + M / 2 / r))
for name, q in (("ours", compare.ours(sys.argv[1], m)[1](0.0)), ("theirs", compare.theirs(sys.argv[2], m, h)[1](0.0)[0])):
    star = rho > 1e-6
    print(f"{name}: largest error of rho where rho > 1e-6: {abs(q[0] - rho)[star].max() / RC:.2e} of rho_c, {abs(q[0][star] / rho[star] - 1).max():.2e} relative; of alpha {abs(q[5] / alpha - 1).max():.2e}")
