"""The whole judge on a made-up wave that carries exactly the published energy: every line must be inside, and one that carries 5 % more must fail."""
import os, subprocess, sys, tempfile
import h5py, numpy as np
J = os.path.join(os.path.dirname(os.path.abspath(__file__)), "judge.py"); t = np.arange(0, 196, 1.0); x = np.arange(-60, 260, 0.01)
N = lambda u: np.exp(-((u - 77) / 8) ** 2) * np.cos(0.37 * (u - 77)); psi = lambda u: (N(u + 1e-4) - N(u - 1e-4)) / 2e-4
for more, want in ((1.0, "passed"), (1.05, "failed")):
    A = np.sqrt(more * 5.39e-4 * 16 * np.pi / (np.sum(N(x) ** 2) * 0.01))
    with tempfile.TemporaryDirectory() as d:
        w, c = d + "/w.h5", d + "/c.h5"
        with h5py.File(w, "w") as f:
            g = f.create_group("waves"); g["t"] = t
            for r in range(25, 65, 5):
                R = r * (1 + 0.5 / r) ** 2; g[f"r{r}_l2m0_re"] = A * psi(t - R - 2 * np.log(R / 2 - 1)) / R; g[f"r{r}_l4m0_re"] = 0 * t
            h = f.create_group("horizon"); h["t"] = np.arange(0, 196, 4.0); h["M_irr"] = np.where(h["t"][:] < 72, np.nan, 0.9990)
        with h5py.File(c, "w") as f:
            g = f.create_group("news"); g["t"] = t
            for l in range(2, 5):
                for m in range(-l, l + 1): g[f"l{l}m{m}_re"] = A * N(t) if (l, m) == (2, 0) else 0 * t; g[f"l{l}m{m}_im"] = 0 * t
        out = subprocess.run([sys.executable, "-B", J, "--judge", w, w, c, c, c, c], capture_output=True, text=True).stdout
    print(out); assert f"VERDICT: {want}" in out
