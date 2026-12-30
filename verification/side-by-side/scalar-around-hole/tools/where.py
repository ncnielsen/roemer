"""Where a saved state is largest: where.py chk_NNNNNN.3d.hdf5     (needs h5py; reads only)
For each level: the largest |Theta|, |K|, |Pi| and |phi - 1| and the place, in M from the hole. Theta is zero in an exact solution. Used on the saved state of the run that broke down (../PLAN.md, section 11)."""
import sys
import h5py, numpy as np

WANTED = {"Theta": 0.0, "K": 0.0, "Pi": 0.0, "phi": 1.0}


def scan(path):
    """rows: level, spacing, time, name, value, (x, y, z)"""
    out = []
    with h5py.File(path, "r") as f:
        n = int(f.attrs["num_components"]); name = lambda v: v.decode() if isinstance(v, bytes) else str(v); names = [name(f.attrs[f"component_{i}"]) for i in range(n)]
        levels = sorted((k for k in f if k.startswith("level_")), key=lambda k: int(k[6:])); size = None
        for key in levels:
            g = f[key]; dx = float(g.attrs["dx"]); data = g["data:datatype=0"]; off = g["data:offsets=0"][()]; best = {}
            for b, box in enumerate(g["boxes"][()]):
                lo, hi = np.array([int(box[i]) for i in range(3)]), np.array([int(box[i]) for i in range(3, 6)]); m = hi - lo + 1; total = int(off[b + 1] - off[b])
                gh = next(k for k in range(9) if np.prod(m + 2 * k) * n == total); a = data[int(off[b]):int(off[b + 1])].reshape(n, *(m + 2 * gh)[::-1])
                if gh: a = a[:, gh:-gh, gh:-gh, gh:-gh]
                for v, zero in WANTED.items():
                    u = np.abs(a[names.index(v)] - zero); u = np.where(np.isfinite(u), u, np.inf); k = np.unravel_index(u.argmax(), u.shape)
                    if v not in best or u[k] > best[v][0]: best[v] = (float(u[k]), (lo + np.array(k[::-1]) + 0.5) * dx)
            if size is None: size = dx * (max(int(q[3]) for q in g["boxes"][()]) + 1)
            for v, (q, x) in best.items(): out.append((int(key[6:]), dx, float(g.attrs["time"]), v, q, tuple(x - np.array([size / 2, size / 2, 0]))))
    return out


if __name__ == "__main__":
    for l, dx, t, v, q, x in scan(sys.argv[1]): print(f"t {t:7.2f}  level {l} (spacing {dx:.3f})  {v:5s} {q:.3e} at ({x[0]:8.2f}, {x[1]:8.2f}, {x[2]:8.2f})")
