"""On paper, no run: what differs from grid to grid in the shell-alone test T1 (python3 tools/shell_oddgrid.py).
1 where the fixed radii fall between the radial points; 2 how the 6-point interpolation between patches sits: its error constant
|prod(s - k)|/720 at every ghost point, times the angular spacing^6, against a smooth h^6; and how many stencils are off-centre."""
import numpy as np

print("grid | points per patch edge | layers | inner edge, 1.714M, 1.851M, 2.0M, outer edge in units of h from the inner edge")
for n in (8, 12, 16, 20, 24):
    print(f"M/{n}", 2 * n, int(1.25 * n) + 1, [round((r - 1.3) * n, 2) for r in (1.3, 1.7141, 1.8514, 2.0, 2.55)])
print("\ngrid | per ghost layer 1, 2, 3: largest error constant, its mean, off-centre share, largest x (M/n)^6 relative to M/8's")
base = None
for n in (8, 12, 16, 20, 24):
    na = 2 * n
    d = np.pi / 2 / na
    b = -np.pi / 4 + (np.arange(na) + 0.5) * d
    out = []
    for g in range(3):
        a = np.pi / 4 + (g + 0.5) * d
        f = (np.arctan(np.tan(b) / np.tan(a)) + np.pi / 4) / d - 0.5
        lo = np.clip(np.floor(f) - 2, 0, na - 6)
        s = f - lo
        c = np.abs(np.prod([s - k for k in range(6)], axis=0)) / 720
        out.append((c.max(), c.mean(), np.mean(lo != np.floor(f) - 2)))
    m = max(o[0] for o in out) / n ** 6
    base = base or m
    print(f"M/{n}", " | ".join(f"{o[0]:.2e} {o[1]:.2e} {o[2]:.2f}" for o in out), f"| {m / base:.2e}, smooth {(8 / n) ** 6:.2e}")
