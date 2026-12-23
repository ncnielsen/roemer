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

def growth(n, b, sig, variant, c=1.0):
    """Shift b, light speed c (both in coordinate units)."""
    d1 = op(n, np.array([0, 1, -8, 0, 8, -1, 0]) / 12)
    d2 = op(n, np.array([0, -1, 16, -30, 16, -1, 0]) / 12)
    d6 = op(n, np.array([1, -6, 15, -20, 15, -6, 1.0]))
    one, zero = np.eye(n), np.zeros((n, n))
    if variant == "W2":
        a = np.block([[b * d1, one], [c * c * d2, b * d1]])
    else:
        a = np.block([[zero, one], [(c * c - b * b) * d2 + (b * b / 12 * d6 if variant == "W1" else 0), 2 * b * d1]])
    a = a + sig / 64 * np.block([[d6, zero], [zero, d6]])
    z = 0.25 * np.linalg.eigvals(a)
    return np.abs(1 + z + z ** 2 / 2 + z ** 3 / 6 + z ** 4 / 24).max()

def growth_profile(n, sig, variant):
    """The same along the shell's radius with the true speeds of a hole without spin: 1.3M to 2.55M at spacing M/n, zero beyond the outer edge.
    Lower-order terms are left out."""
    m = int(1.25 * n) + 1
    r = (1.3 + np.arange(m) / n)[:, None]
    b, c = 2 / (r + 2), r / (r + 2)
    d1 = op(m, np.array([0, 1, -8, 0, 8, -1, 0]) / 12)
    d2 = op(m, np.array([0, -1, 16, -30, 16, -1, 0]) / 12)
    d6 = op(m, np.array([1, -6, 15, -20, 15, -6, 1.0]))
    one, zero = np.eye(m), np.zeros((m, m))
    if variant == "W2":
        a = np.block([[b * d1, one], [c * c * d2, b * d1]])
    else:
        a = np.block([[zero, one], [(c * c - b * b) * d2 + (b * b / 12 * d6 if variant == "W1" else 0), 2 * b * d1]])
    a = a + sig / 64 * np.block([[d6, zero], [zero, d6]])
    z = 0.25 * np.linalg.eigvals(a)
    return np.abs(1 + z + z ** 2 / 2 + z ** 3 / 6 + z ** 4 / 24).max()

if __name__ == "__main__":
    for v in ("W0", "W1", "W2"):
        for sig in (0.3, 0.1, 0.0):
            print(f"\n{v}, dissipation {sig}\n\n| shift | 64 points | 128 | 256 |\n|---|---|---|---|")
            for b in (1.05, 1.2, 1.5, 1.75, 2.0):
                print(f"| {b} | " + " | ".join(f"{growth(n, b, sig, v):.6f}" for n in (64, 128, 256)) + " |", flush=True)
    # the shell's own numbers, Kerr-Schild without spin: shift 2/(R + 2), light speed R/(R + 2) along the radius
    print("\nAt the shell's own speeds, spin 0, 64 and 128 points\n\n| radius | variant | dissipation 0.3 | 0.1 | 0.05 |\n|---|---|---|---|---|")
    for r in (1.3, 1.5, 1.8):
        for v in ("W0", "W1"):
            print(f"| {r}M | {v} | " + " | ".join(f"{max(growth(n, 2 / (r + 2), sig, v, r / (r + 2)) for n in (64, 128)):.5f}" for sig in (0.3, 0.1, 0.05)) + " |", flush=True)

    print("\nAlong the shell's radius with the true profile, spin 0\n\n| variant, dissipation | M/12 | M/16 | M/20 | M/24 | M/32 | M/48 |\n|---|---|---|---|---|---|---|")
    for v, sig in (("W0", 0.3), ("W0", 0.1), ("W1", 0.3), ("W1", 0.1), ("W2", 0.3)):
        print(f"| {v}, {sig} | " + " | ".join(f"{growth_profile(n, sig, v):.5f}" for n in (12, 16, 20, 24, 32, 48)) + " |", flush=True)
