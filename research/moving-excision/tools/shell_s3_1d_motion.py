"""Test F0 of docs/plan_shells_s3_motion.md: as tools/shell_s3_1d.py (E0, variant W1), on a grid that moves with speed c against the coordinates:
  u_t = q + c u_x,  q_t = 2b q_x + (1 - b^2) u_xx + b^2 d6 u/12 + c q_x   (h = 1, light speed 1, shift b > 1, the shift term with b, not b + c).
Only cases where both signals leave at the left edge (b + c > 1). Growth per step, largest of 64 and 128 points.
F0b, added after F0 (see the plan's note): the same along a radius of the shell with the true shift, light speed and grid speed of the moving hole, in front, behind
and at the side; exact (zero) values beyond the outer edge as in F2. Run: python3 tools/shell_s3_1d_motion.py"""
import numpy as np
from ks import boost_matrix, single_hole_adm
from shell_s3_1d import op


def speeds(r, n, v, hole):
    """Shift, light speed and grid speed along the radius R = r of the shell, in the direction n of the hole's rest frame: components along dR."""
    g = 1 / np.sqrt(1 - v * v)
    N = np.array([g * n[0], n[1], n[2]])
    if hole == "H":
        s, across = 2 / (1 + r), (1 + 1 / r) ** 2
        G = np.zeros((4, 4, len(r)))
        G[0, 0] = s - 1
        for i in range(3):
            G[0, i + 1] = G[i + 1, 0] = s * s * n[i]
            for j in range(3):
                G[i + 1, j + 1] = ((1 + s) * (1 + s * s) - across) * n[i] * n[j] + (across if i == j else 0)
        L = boost_matrix((v, 0, 0))
        gi = np.linalg.inv(np.einsum("ca,db,cd...->...ab", L, L, G))
        al2 = -1 / gi[:, 0, 0]
        be = (gi[:, 0, 1:] * al2[:, None]).T
        gu = np.moveaxis(gi[:, 1:, 1:] + np.einsum("i...,j...->...ij", be, be) / al2[:, None, None], 0, -1)
        al = np.sqrt(al2)
    else:
        al, be, gu, _ = single_hole_adm(r * n[0] / g, r * n[1], r * n[2], 1.0, hole, (v, 0, 0), (0.0, 0.0, 0.0))
    return np.einsum("i...,i->...", be, N), al * np.sqrt(np.einsum("ij...,i,j->...", gu, N, N)), v * N[0]


def growth_profile(m, r_in, n, v, hole, sig=0.3):
    """Spacing M/m, shell 1.25M thick; lower-order terms left out."""
    k = int(1.25 * m) + 1
    b, l, c = speeds(r_in + np.arange(k) / m, np.array(n, float), v, hole)
    b, l = b[:, None], l[:, None]
    d1 = op(k, np.array([0, 1, -8, 0, 8, -1, 0]) / 12)
    d2 = op(k, np.array([0, -1, 16, -30, 16, -1, 0]) / 12)
    d6 = op(k, np.array([1, -6, 15, -20, 15, -6, 1.0]))
    a = np.block([[c * d1, np.eye(k)], [(l * l - b * b) * d2 + b * b / 12 * d6, 2 * b * d1 + c * d1]])
    a = a + sig / 64 * np.block([[d6, 0 * d6], [0 * d6, d6]])
    z = 0.25 * np.linalg.eigvals(a)
    return np.abs(1 + z + z ** 2 / 2 + z ** 3 / 6 + z ** 4 / 24).max()


def growth(n, b, c, sig, term=True):
    d1 = op(n, np.array([0, 1, -8, 0, 8, -1, 0]) / 12)
    d2 = op(n, np.array([0, -1, 16, -30, 16, -1, 0]) / 12)
    d6 = op(n, np.array([1, -6, 15, -20, 15, -6, 1.0]))
    a = np.block([[c * d1, np.eye(n)], [(1 - b * b) * d2 + (b * b / 12 * d6 if term else 0), (2 * b + c) * d1]])
    a = a + sig / 64 * np.block([[d6, 0 * d6], [0 * d6, d6]])
    z = 0.25 * np.linalg.eigvals(a)
    return np.abs(1 + z + z ** 2 / 2 + z ** 3 / 6 + z ** 4 / 24).max()


if __name__ == "__main__":
    C = (-0.5, -0.3, -0.1, 0.0, 0.1, 0.3, 0.5)
    for term in (True, False):
        print(f"\nDissipation 0.3, {'with' if term else 'without'} the shift term\n\n| shift | " + " | ".join(f"c = {c}" for c in C) + " |\n|" + "---|" * (len(C) + 1))
        for b in (1.05, 1.2, 1.5, 1.75, 2.0):
            print(f"| {b} | " + " | ".join(f"{max(growth(n, b, c, 0.3, term) for n in (64, 128)):.5f}" if b + c > 1 else "–" for c in C) + " |", flush=True)

    print("\nF0b: along the shell's radius with the true speeds, dissipation 0.3, shift term; largest of M/12, 16, 24, 32 (and M/48)\n")
    dirs = {"front": (1, 0, 0), "behind": (-1, 0, 0), "side +y": (0, 1, 0), "side -y": (0, -1, 0), "pole": (0, 0, 1), "behind, 45 deg": (-0.5 ** 0.5, 0.5 ** 0.5, 0)}
    print("| hole | v | " + " | ".join(dirs) + " |\n|" + "---|" * (len(dirs) + 2))
    for name, hole, r_in in (("K, spin 0", 0.0, 1.3), ("K, spin 0.7", 0.7, 1.3), ("H", "H", 0.6)):
        for v in (0.0, 0.1, 0.3, 0.5):
            print(f"| {name} | {v} | " + " | ".join(f"{max(growth_profile(m, r_in, d, v, hole) for m in (12, 16, 24, 32, 48)):.6f}" for d in dirs.values()) + " |", flush=True)
