"""Stage 1, item 3: the 1D second-order wave equation with a moving excision point.

Model (plan's P1 with constant flow): psi_tt + 2 w psi_xt + w^2 psi_xx = c^2 psi_xx, c = 1, w < 0 constant; characteristic
speeds w +- c. The evolved region is x >= x_b(t) = x_b0 + V t, the excised region lies to the left. Grid spacing h = 1,
RK4 with dt = C h, C = 0.25 (the GH code's Courant factor). The mask is frozen during a step; when the surface has moved
by one cell (every n = 1/(|V| C) steps) the first point is removed (V > 0, leading edge) or a new point is uncovered and
filled (V < 0, trailing edge).

Because the coefficients are constant and dt/h is fixed, the map over one such period (n RK4 steps, then the event, then
re-indexing so that the surface sits at index 0 again) is a fixed matrix T, independent of h. Its spectral radius rho
decides stability: rho > 1 means growth by rho per period, i.e. a rate ln(rho) |V| / (C... ) ~ 1/h that grows as the grid
is refined; rho <= 1 with bounded powers means stable. The far end of the window is a supersonic inflow boundary with
zero data.

Schemes (all fourth order in the interior):
  sbp_wide   Pi = psi_t + w D1 psi;  psi_t = Pi - w D1 psi,  Pi_t = -w D1 Pi + c^2 D1 D1 psi;  D1 the diagonal-norm
             SBP (2,4) operator (norm 17/48, 59/48, 43/48, 49/48; checked below). Calabrese's Method 3 with the wide
             second derivative: the energy ||Pi||_H^2 + c^2 ||D1 psi||_H^2 obeys an exact identity whose boundary
             term is negative iff w + c <= 0 (README).
  pi_narrow  the same reduction with the GH code's stencils (D1: D1_F, D1_B, D1_C; D2 narrow: D2_F, D2_B, D2_C).
  gh         the GH code's second-order form: psi_tt = -2 w D1 psi_t + (c^2 - w^2) D2 psi + w^2 delta^6 psi / 12 (the
             shift term of spacetime::gh) where three points lie on both sides.
Kreiss–Oliger dissipation sigma delta^6 / 64 (h = 1) on both variables where three points lie on both sides, as in
spacetime::gh.

Fills of an uncovered point: F1-p: Lagrange extrapolation along the grid line from the first p evolved points
(p = 1 copy, ..., p = 4 cubic, p = 5 quartic); F3: one semi-Lagrangian step of the characteristic variables
R+- = Pi +- c psi_x (speeds w -+ c) and of psi (speed w) from the previous time level, with cubic interpolation on the
two refilled points (cubic extrapolation) and the first two evolved points. In 1D the surface normal is the grid line,
so F2 = F1.

Usage: python3 energy.py   -> results/stage1/energy_1d.csv, periodic_1d.csv
"""
import os

import numpy as np

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", "stage1")
C = 0.25
c = 1.0
N = 64

# GH stencils (solver/src/spacetime/gh/stencils.rs on feat/sgb), weights / 12 h or / 12 h^2
D1_C = ([-2, -1, 1, 2], [1, -8, 8, -1])
D1_B = ([-1, 0, 1, 2, 3], [-3, -10, 18, -6, 1])
D1_F = ([0, 1, 2, 3, 4], [-25, 48, -36, 16, -3])
D2_C = ([-2, -1, 0, 1, 2], [-1, 16, -30, 16, -1])
D2_B = ([-1, 0, 1, 2, 3, 4], [10, -15, -4, 14, -6, 1])
D2_F = ([0, 1, 2, 3, 4, 5], [45, -154, 214, -156, 61, -10])
D6 = ([-3, -2, -1, 0, 1, 2, 3], [12, -72, 180, -240, 180, -72, 12])  # 12 * delta^6, so / 12 gives delta^6


def stencil_matrix(rows):
    A = np.zeros((N, N))
    for i in range(N):
        off, wts = rows(i)
        for o, wt in zip(off, wts):
            j = i + o
            if 0 <= j < N:  # beyond the far end: zero inflow data
                A[i, j] += wt / 12.0
    return A


def gh_d1():
    return stencil_matrix(lambda i: D1_F if i == 0 else D1_B if i == 1 else D1_C)


def gh_d2():
    return stencil_matrix(lambda i: D2_F if i == 0 else D2_B if i == 1 else D2_C)


def delta6():
    return stencil_matrix(lambda i: D6)


def sbp_d1():
    """Diagonal-norm SBP (2,4) first derivative, left boundary block; interior D1_C."""
    D = np.zeros((N, N))
    D[:4, :6] = np.array([[-24 / 17, 59 / 34, -4 / 17, -3 / 34, 0, 0],
                          [-1 / 2, 0, 1 / 2, 0, 0, 0],
                          [4 / 43, -59 / 86, 0, 59 / 86, -4 / 43, 0],
                          [3 / 98, 0, -59 / 98, 0, 32 / 49, -4 / 49]])
    for i in range(4, N):
        for o, wt in zip(*D1_C):
            if 0 <= i + o < N:
                D[i, i + o] = wt / 12.0
    return D


def check_sbp():
    """H D1 + (H D1)^T = diag(-1, 0, ...) near the left end; order 2 at the boundary rows, 4 inside."""
    D = sbp_d1()
    H = np.ones(N)
    H[:4] = np.array([17, 59, 43, 49]) / 48
    Q = H[:, None] * D
    B = np.zeros((20, 20))
    B[0, 0] = -1
    assert np.allclose((Q + Q.T)[:20, :20], B), "SBP property fails"
    x = np.arange(N, dtype=float)
    for p in range(1, 5):
        exact = p * x ** (p - 1)
        lo = 0 if p <= 2 else 4
        assert np.allclose((D @ x**p)[lo:20], exact[lo:20]), f"accuracy p={p}"
    for D2 in (gh_d2(),):
        for p in range(0, 5):
            exact = p * (p - 1) * x ** max(p - 2, 0)
            assert np.allclose((D2 @ x**p)[:20], exact[:20]), f"D2 accuracy p={p}"
    return True


def interior_mask(reach=3):
    m = np.zeros(N)
    m[reach:N - reach] = 1.0
    return m


def rhs_matrix(scheme, w, sigma):
    I = np.eye(N)
    m3 = interior_mask(3)[:, None]
    KO = sigma * m3 * delta6() / 64.0  # symbol -sigma sin^6(theta/2): damping
    if scheme == "sbp_wide":
        D1 = sbp_d1()
        return np.block([[-w * D1 + KO, I], [c * c * D1 @ D1, -w * D1 + KO]])
    if scheme == "pi_narrow":
        D1, D2 = gh_d1(), gh_d2()
        return np.block([[-w * D1 + KO, I], [c * c * D2, -w * D1 + KO]])
    if scheme in ("gh", "gh_noterm"):
        D1, D2 = gh_d1(), gh_d2()
        L = (c * c - w * w) * D2
        if scheme == "gh":
            L = L + w * w * m3 * delta6() / 12.0
        return np.block([[KO, I], [L, -2 * w * D1 + KO]])
    raise ValueError(scheme)


def rk4(A, dt):
    M = dt * A
    I = np.eye(A.shape[0])
    return I + M @ (I + M @ (I / 2 + M @ (I / 6 + M / 24)))


def lagrange(nodes, x):
    out = []
    for k, xk in enumerate(nodes):
        v = 1.0
        for m, xm in enumerate(nodes):
            if m != k:
                v *= (x - xm) / (xk - xm)
        out.append(v)
    return np.array(out)


def fill_rows_f1(p):
    cs = lagrange(list(range(p)), -1.0)
    R = np.zeros((2, 2 * N))
    R[0, :p] = cs
    R[1, N:N + p] = cs
    return R


def fill_rows_f3(scheme, w):
    """New point's state as a linear map of the PREVIOUS level's state (2 x 2N)."""
    D1 = sbp_d1() if scheme == "sbp_wide" else gh_d1()
    dt = C
    ext = np.zeros((4, N))  # values at nodes -2, -1, 0, 1 from nodes 0..3 (refill = cubic extrapolation)
    ext[0, :4] = lagrange([0, 1, 2, 3], -2.0)
    ext[1, :4] = lagrange([0, 1, 2, 3], -1.0)
    ext[2, 0] = 1
    ext[3, 1] = 1
    I = np.eye(N)
    Z = np.zeros((N, N))
    psi = np.hstack([I, Z])
    Pi = np.hstack([w * D1, I]) if scheme.startswith("gh") else np.hstack([Z, I])
    psix = D1 @ psi
    nodes = [-2.0, -1.0, 0.0, 1.0]
    Rp = lagrange(nodes, -1.0 - (w - c) * dt) @ ext @ (Pi + c * psix)
    Rm = lagrange(nodes, -1.0 - (w + c) * dt) @ ext @ (Pi - c * psix)
    xf = -1.0 - w * dt
    psi_f = lagrange(nodes, xf) @ ext @ psi
    Pi_f = lagrange(nodes, xf) @ ext @ Pi
    Pi_new = 0.5 * (Rp + Rm)
    psi_new = psi_f + 0.5 * dt * (Pi_f + Pi_new)
    psix_new = (Rp - Rm) / (2 * c)
    if scheme.startswith("gh"):
        return np.vstack([psi_new, Pi_new - w * psix_new])
    return np.vstack([psi_new, Pi_new])


def period_map(scheme, w, V, sigma, fill):
    S = rk4(rhs_matrix(scheme, w, sigma), C)
    if V == 0:
        return np.linalg.matrix_power(S, 8), 8
    n = int(round(1.0 / (abs(V) * C)))
    Sn1 = np.linalg.matrix_power(S, n - 1)
    Sn = S @ Sn1
    P = np.zeros((2 * N, 2 * N))
    if V > 0:  # leading edge: drop index 0, zero enters at the far end
        for var in range(2):
            for i in range(N - 1):
                P[var * N + i, var * N + i + 1] = 1
        return P @ Sn, n
    for var in range(2):  # trailing edge: a point is uncovered at the left
        for i in range(1, N):
            P[var * N + i, var * N + i - 1] = 1
    R = fill_rows_f3(scheme, w) @ Sn1 if fill == "F3" else fill_rows_f1(int(fill[3:])) @ Sn
    T = P @ Sn
    T[0, :] = R[0]
    T[N, :] = R[1]
    return T, n


def rho(T):
    return float(np.max(np.abs(np.linalg.eigvals(T))))


def growth(T, periods=200):
    G = np.eye(T.shape[0])
    best = 1.0
    for _ in range(periods):
        G = T @ G
        best = max(best, np.linalg.norm(G, 2))
        if best > 1e12:
            break
    return best


def periodic_check():
    """Amplification per RK4 step of the interior schemes (von Neumann, periodic)."""
    rows = []
    th = np.linspace(0, np.pi, 721)
    for scheme in ("sbp_wide", "pi_narrow", "gh", "gh_noterm"):
        for w in (-0.5, -1.05, -1.5):
            for sigma in (0.0, 0.1, 0.5):
                g = 0.0
                for t in th:
                    d1 = 1j * (8 * np.sin(t) - np.sin(2 * t)) / 6
                    d2 = -(30 - 32 * np.cos(t) + 2 * np.cos(2 * t)) / 12
                    d6 = -64 * np.sin(t / 2) ** 6
                    ko = sigma * d6 / 64
                    if scheme == "sbp_wide":
                        A = np.array([[-w * d1 + ko, 1], [c * c * d1 * d1, -w * d1 + ko]])
                    elif scheme == "pi_narrow":
                        A = np.array([[-w * d1 + ko, 1], [c * c * d2, -w * d1 + ko]])
                    else:
                        L = (c * c - w * w) * d2 + (w * w * d6 / 12 if scheme == "gh" else 0)
                        A = np.array([[ko, 1], [L, -2 * w * d1 + ko]])
                    g = max(g, np.max(np.abs(np.linalg.eigvals(rk4(A, C)))))
                rows.append(dict(scheme=scheme, w=w, sigma=sigma, max_amp_per_step=g))
    return rows


def write(rows, name):
    keys = list(rows[0].keys())
    with open(os.path.join(OUT, name), "w") as f:
        f.write(",".join(keys) + "\n")
        for r in rows:
            f.write(",".join(f"{r[k]:.6g}" if isinstance(r[k], float) else str(r[k]) for k in keys) + "\n")


def main():
    check_sbp()
    os.makedirs(OUT, exist_ok=True)
    pc = periodic_check()
    for r in pc:
        print("periodic", r, flush=True)
    write(pc, "periodic_1d.csv")
    rows = []
    for scheme in ("sbp_wide", "pi_narrow", "gh"):
        for w in (-1.05, -1.5, -0.8):
            for sigma in (0.0, 0.1, 0.5):
                for V in (0.0, 0.1, 0.25, 0.5, -0.1, -0.25, -0.5, -1.0):
                    fills = ("F1-1", "F1-2", "F1-3", "F1-4", "F1-5", "F3") if V < 0 else ("-",)
                    for fill in fills:
                        T, n = period_map(scheme, w, V, sigma, fill)
                        lam = w + c
                        row = dict(scheme=scheme, w=w, sigma=sigma, V=V, fill=fill, steps_per_event=n,
                                   grid_outflow=lam <= 0, surface_outflow=lam - V <= 0,
                                   rho=rho(T), growth200=growth(T))
                        rows.append(row)
                        print(row, flush=True)
    write(rows, "energy_1d.csv")


if __name__ == "__main__":
    main()
