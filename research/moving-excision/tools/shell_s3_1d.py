"""Test E0 of docs/plan_shells_s3_rest.md: growth per step of the 1D shifted wave equation
  u_tt = 2b u_xt + (1 - b^2) u_xx,  light speed 1, shift b > 1: both signals leave at the left edge.
Fourth-order centred differences, three ghosts at the left edge by five-point extrapolation (the shell's inner edge), zero data beyond the
right end, dissipation sigma (sigma/64) d6, RK4 with step 0.25 (h = 1). The growth is the spectral radius of the step matrix.
W0: (u, q = u_t), no cure. W1: with the shift term b^2 d6 u/12 in q_t. W2: (u, p = u_t - b u_x). Run: python3 tools/shell_s3_1d.py"""
import numpy as np

def ext(n):
    """(n + 6) x n: interior values to values with ghosts."""
    e = np.zeros((n + 6, n))
    e[3:n + 3] = np.eye(n)
    for i in (2, 1, 0):
        e[i] = 5 * e[i + 1] - 10 * e[i + 2] + 10 * e[i + 3] - 5 * e[i + 4] + e[i + 5]
    return e

def op(n, c):
    d = np.zeros((n, n + 6))
    for i in range(n):
        d[i, i:i + 7] = c
    return d @ ext(n)

def growth(n, b, sig, variant):
    d1 = op(n, np.array([0, 1, -8, 0, 8, -1, 0]) / 12)
    d2 = op(n, np.array([0, -1, 16, -30, 16, -1, 0]) / 12)
    d6 = op(n, np.array([1, -6, 15, -20, 15, -6, 1.0]))
    one, zero = np.eye(n), np.zeros((n, n))
    if variant == "W2":
        a = np.block([[b * d1, one], [d2, b * d1]])
    else:
        a = np.block([[zero, one], [(1 - b * b) * d2 + (b * b / 12 * d6 if variant == "W1" else 0), 2 * b * d1]])
    a = a + sig / 64 * np.block([[d6, zero], [zero, d6]])
    z = 0.25 * np.linalg.eigvals(a)
    return np.abs(1 + z + z ** 2 / 2 + z ** 3 / 6 + z ** 4 / 24).max()

if __name__ == "__main__":
    for v in ("W0", "W1", "W2"):
        for sig in (0.3, 0.1, 0.0):
            print(f"\n{v}, dissipation {sig}\n\n| shift | 64 points | 128 | 256 |\n|---|---|---|---|")
            for b in (1.05, 1.2, 1.5, 1.75, 2.0):
                print(f"| {b} | " + " | ".join(f"{growth(n, b, sig, v):.6f}" for n in (64, 128, 256)) + " |", flush=True)
