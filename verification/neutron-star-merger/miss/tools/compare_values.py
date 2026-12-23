"""Compare two files of lorene-export point by point: python3 compare_values.py OLD.values NEW.values
For each of the 24 fields: number of values that differ, the largest difference over the field's largest value, and where."""
import struct, sys
import numpy as np
NAMES = "x y z lapse beta_x beta_y beta_z g_xx g_xy g_xz g_yy g_yz g_zz k_xx k_xy k_xz k_yy k_yz k_zz nbar eps u_x u_y u_z".split()


def head(p):
    with open(p, "rb") as f:
        assert f.read(8) == b"NRLVAL02"
        n = struct.unpack("<Q", f.read(8))[0]; c = np.frombuffer(f.read(8 * 29), "<f8"); f.read(200)
        f.read(struct.unpack("<Q", f.read(8))[0]); return n, c, f.tell()


(a, b) = sys.argv[1:3]
(n, ca, oa), (nb, cb, ob) = head(a), head(b)
print("points", n, nb, "; largest relative difference of the 29 constants and scalars", np.max(np.abs(ca - cb) / np.maximum(np.abs(ca), 1e-300)))
assert n == nb
A = np.memmap(a, "<f8", "r", oa, (24, n)); B = np.memmap(b, "<f8", "r", ob, (24, n))
for k, name in enumerate(NAMES):
    d = np.abs(A[k] - B[k]); i = int(np.argmax(d)); m = np.abs(A[k]).max()
    print(f"{name:7s} differ {np.count_nonzero(d):8d}  max|difference|/max|field| {d[i] / m if m else 0:.2e} at ({A[0][i] / 1.476687:.3f}, {A[1][i] / 1.476687:.3f}, {A[2][i] / 1.476687:.3f})")
