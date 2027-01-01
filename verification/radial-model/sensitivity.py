"""How sensitive the leading growth rates are (not in the plan): condition number of the eigenvalue, 1/|left . right| with unit vectors,
in the norm of the values at the points, E1 on the spectral grid; and the leading modes of D3 at fourth order. python3 sensitivity.py"""
from model import *

for d in ("D1", "D2rho", "D3"):
    for N in (48, 64):
        w, V = Case(Cheb(N, 1.5, 32.0), "E1", d).modes()
        U = np.linalg.inv(V)
        print(f"E1 {d} N {N} rate {w[0].real:+.4e} condition {np.linalg.norm(U[0]) * np.linalg.norm(V[:, 0]):.1e}", flush=True)
for s in (0.1, 0.5):
    for N in (140, 200, 240):
        c = Case(Points(N, 1.5, 32.0, 4, s), "E1", "D3"); w, V = c.modes()
        for k in [k for k in range(4) if w[k].imag >= 0][:2]:
            m = c.measures(V[:, k]); print(f"E1 D3 order 4 dissipation {s} N {N} mode {w[k]:.4e} peak {m['peak']:.2f} half {m['half']:.2f} kappa {m['kappa']:.3f}", flush=True)
