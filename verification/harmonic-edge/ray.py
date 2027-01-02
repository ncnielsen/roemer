"""The outgoing constraint wave with constant damping in flat space, along x: □C_a = g0 (d_t C_a + t_a d^b C_b), C_a = A_a exp(-i w t + i k x).
Unknowns C_t, C_x, C_y. For every outgoing root k: the rate -(D C)/C with D = d_t + d_x, and the remainder of the derived condition."""
import numpy as np
g0 = 1.0
for w in (0.01, 0.1, 1, 10, 100, 1000):
    # □ = w^2 - k^2; C_y, C_x: w^2 - k^2 = -i w g0;  C_t: w^2-k^2 = -2 i w g0, driven by C_x
    ks = np.sqrt(w*w + 1j*w*g0); kt = np.sqrt(w*w + 2j*w*g0)
    rate = lambda k: -1j*(k - w)
    # driven: (w^2-k^2+2 i w g0) C_t = -i k g0 C_x at k = ks
    Cx = 1.0; Ct = -1j*ks*g0*Cx/(w*w - ks**2 + 2j*w*g0)
    D = -rate(ks)
    rem = D*Ct + g0*Ct + 0.5*g0*Cx
    print(f"w {w:7.2f}: spatial parts fall at {rate(ks).real:.4f}, C_t alone at {rate(kt).real:.4f} (1/M, g0 = 1); C_t/C_x {Ct:.3f}; remainder of D C_t + g0 C_t + g0/2 C_x: {abs(rem):.1e}")
