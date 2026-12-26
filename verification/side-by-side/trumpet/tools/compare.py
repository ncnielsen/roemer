"""Error of the conformal metric on the x axis in both codes, one reader (../PLAN.md, section 8): compare.py FOLDER_OF_exact_slice C NAME=PATH...
PATH: a folder <run>_fields of Roemer, or an output folder of the Einstein Toolkit with the lines y = z = 0 of ADMBase::metric. C: the hole's place.
Each radius from the finest box that has it, up to 26 points from the middle (Roemer's box ends at 32, of which the last ones are filled from outside)."""
import glob, os, sys
import h5py, numpy as np

sys.path.insert(0, sys.argv[1])
import exact_slice

C = float(sys.argv[2])
KEEP, TIMES = 26, np.arange(9.0, 21.1, 1.5)
BINS = ((1.13, 2), (2, 4), (4, 8), (8, 12), (12, 20), (20, 48))


def roemer(folder):
    for p in sorted(glob.glob(folder + "/*.h5")):
        with h5py.File(p) as f:
            L = {}
            for g in f.values():
                o, h = g.attrs["origin_xyz"], float(g.attrs["spacing"])
                a = g["gt_xx"][0]
                L[h] = (o[0] + h * np.arange(a.shape[1]), a[int(round(-o[1] / h))])
            yield round(float(f.attrs["time"]), 6), L


def toolkit(folder):
    """one file a component; columns: iteration, time level, level, component, map, i, j, k, time, x, y, z, value"""
    D = [np.loadtxt(f"{folder}/{v}.x.asc") for v in ("gxx", "gxy", "gxz", "gyy", "gyz", "gzz")]
    assert all(np.array_equal(q[:, :12], D[0][:, :12]) for q in D)
    d = np.column_stack([D[0][:, :12]] + [q[:, 12] for q in D])
    d = d[d[:, 1] == 0]
    for t in np.unique(d[:, 8]):
        L = {}
        for l in np.unique(d[:, 2]):
            q = d[(d[:, 8] == t) & (d[:, 2] == l)]
            q = q[np.unique(np.round(q[:, 9], 9), return_index=True)[1]]
            assert np.abs(q[:, 10:12]).max() < 1e-9
            xx, xy, xz, yy, yz, zz = q[:, 12:18].T
            det = xx * (yy * zz - yz**2) - xy * (xy * zz - yz * xz) + xz * (xy * yz - yy * xz)
            L[6.0 / 2 ** int(l)] = (q[:, 9], xx / det ** (1 / 3))
        yield round(float(t), 6), L


def errors(L):
    """r, error, its smooth part (short waves of two and three points taken out), from the finest box that has each point"""
    R, E, S, inner = [], [], [], 0.0
    for h in sorted(L):
        x, v = L[h]
        r = np.sqrt((x - C) ** 2 + 2 * C**2)
        q, n = np.asarray(exact_slice.exact(np.maximum(r, 1e-3))["q"]), (x - C) / r
        e = v - (q ** (-2 / 3) + (q ** (4 / 3) - q ** (-2 / 3)) * n**2)
        s = np.convolve(e, [-1 / 16, 4 / 16, 10 / 16, 4 / 16, -1 / 16], "same")
        m = (np.abs(x) > inner) & (np.abs(x) <= KEEP * h + 1e-9) & (r > 1.13)
        inner = KEEP * h + 1e-9
        R, E, S = R + list(r[m]), E + list(e[m]), S + list(s[m])
    return np.array(R), np.array(E), np.array(S)


if __name__ == "__main__":
    print("gt_xx minus the exact slice, in 1e-6. mean: root mean square of the smooth part over the outputs from 9M to 21M")
    print(f"{'run':10}{'4-20M':>9} | " + " ".join(f"{f'{a}-{b}':>8}" for a, b in BINS) + " | largest from 4M to 20M at 10.5M, 21M | largest from the horizon to 48M at 21M")
    result = {}
    for arg in sys.argv[3:]:
        name, path = arg.split("=", 1)
        T = dict(toolkit(path) if glob.glob(path + "/*.x.asc") else roemer(path))
        have = [t for t in TIMES if round(t, 6) in T]
        A = {t: errors(T[round(t, 6)]) for t in have}
        ms = lambda a, b: 1e6 * np.sqrt(np.mean([np.mean(s[(r >= a) & (r < b)] ** 2) for r, _, s in A.values()]))
        big = lambda t, a, b: 1e6 * np.abs(A[t][1][(A[t][0] >= a) & (A[t][0] < b)]).max() if t in A else np.nan
        result[name] = ms(4, 20)
        print(f"{name:10}{ms(4, 20):9.3f} | " + " ".join(f"{ms(a, b):8.3f}" for a, b in BINS) + f" | {big(10.5, 4, 20):8.2f} {big(21.0, 4, 20):8.2f} | {big(21.0, 1.13, 48):8.2f}   ({len(have)} outputs)")
        if 0.0 in T:
            print(f"{'':10}at the start, largest from the horizon to 48M: {1e6 * np.abs(errors(T[0.0])[1][errors(T[0.0])[0] < 48]).max():.2e}")
    for a in result:
        print(a, "over the others:", "  ".join(f"{b} {result[a] / result[b]:.2f}" for b in result if b != a))
