"""Stage 1, item 3 (continued): critical surface speed per fill, and two variants of the GH closure.

Writes results/stage1/scan_1d.csv: rho of the period map for the SBP reduction (sbp_wide) and the GH-stencil reduction
(pi_narrow) at w = -1.5 (speeds -2.5, -0.5: the surface-frame outflow condition holds for |V| < 0.5 on the trailing
edge) for V = -1/(C n), n = 16 ... 5, and every fill; and the GH second-order form with the w^2 term taken as D1 D1
(Calabrese's Method 2) instead of D2 + shift term, at rest.
"""
import os
import numpy as np
import energy as e

rows = []
for scheme in ("sbp_wide", "pi_narrow"):
    for sigma in (0.0, 0.1, 0.5):
        for n in (16, 12, 10, 9, 8, 7, 6, 5):
            V = -1.0 / (e.C * n)
            for fill in ("F1-1", "F1-2", "F1-3", "F1-4", "F1-5", "F3"):
                T, _ = e.period_map(scheme, -1.5, V, sigma, fill)
                rows.append((scheme, sigma, round(V, 4), fill, e.rho(T)))
                print(rows[-1], flush=True)

# GH second-order form with the w^2 term as D1 D1 near the boundary
def gh_wide(w, sigma):
    I = np.eye(e.N)
    D1, D2 = e.gh_d1(), e.gh_d2()
    KO = sigma * e.interior_mask(3)[:, None] * e.delta6() / 64.0
    L = e.c * e.c * D2 - w * w * D1 @ D1
    return np.block([[KO, I], [L, -2 * w * D1 + KO]])

for w in (-1.05, -1.5):
    for sigma in (0.0, 0.1, 0.5):
        S = e.rk4(gh_wide(w, sigma), e.C)
        rows.append(("gh_w2_as_D1D1", sigma, 0.0, "-", e.rho(np.linalg.matrix_power(S, 8))))
        print(rows[-1], flush=True)

with open(os.path.join(e.OUT, "scan_1d.csv"), "w") as f:
    f.write("scheme,sigma,V,fill,rho\n")
    for r in rows:
        f.write(f"{r[0]},{r[1]},{r[2]},{r[3]},{r[4]:.6g}\n")
