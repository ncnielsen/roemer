"""D3 on finer points, see RESULTS.md. Run: python3 finer.py"""
from model import *
f = open("results/d3_finer.txt", "w")
print("D3 on finer points (not in the plan): leading mode", file=f)
for R, want in ((32., 1.381e-2), (48., 1.340e-2)):
    for o, N in ((4, 280), (6, 200), (6, 280)):
        c = Case(Points(N, 1.5, R, o, .1), "E1", "D3"); w = c.modes()[0]
        print(f"E1 R {R:g} order {o} N {N} rate {w[0].real:+.3e} frequency {abs(w[0].imag):.4f}; spectral {want:+.3e}", file=f, flush=True)
for e_, N, want in (("E2", 150, 1.376e-2), ("E3", 110, 1.306e-2), ("E3", 150, 1.306e-2)):
    w = Case(Points(N, 1.5, 32., 6, .5), e_, "D3").modes()[0]
    print(f"{e_} R 32 order 6 N {N} rate {w[0].real:+.3e} frequency {abs(w[0].imag):.4f}; spectral {want:+.3e}", file=f, flush=True)
