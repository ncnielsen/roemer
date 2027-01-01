"""Not in the plan, made after check S2 had missed in one of its cases: the mode of rate zero on finer points (edge at 32M, gamma0 = 0.5/M).

    python3 radial_zero_mode.py RADIAL_MODEL_FOLDER
"""
from radial import *  # noqa: F401,F403

DAMPING["0.5"] = (lambda r: 0.5 + 0 * r, lambda r: 1 + 0 * r, 0.0)
for name, grid in [(f"spectral, N = {n}", Cheb(n, 1.5, 32.0)) for n in (64, 96)] + [(f"fourth-order differences, {n} points", Points(n, 1.5, 32.0)) for n in (150, 200, 250, 300)]:
    w, _ = Edge(grid, "0.5", derived=1.0).modes()
    k = np.argmin(np.abs(w))
    rest = np.delete(w, k)
    print(f"{name}: nearest to zero {w[k].real:+.3e} {w[k].imag:+.1e}i; the next {rest[0].real:+.4e} {abs(rest[0].imag):.4e}i", flush=True)
