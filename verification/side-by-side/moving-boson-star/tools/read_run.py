"""A run of the Toolkit in the quantities of the failed row: read_run.py RUN_FOLDER OUT.csv
t, number (boson number over all boxes), amplitude (largest |phi| at a point of the finest level), x, y, z (centroid of |phi|^2 on the third level, points below 1e-4 of the largest left out: Roemer's own definition), all with Roemer's normalisation of the field."""
import re, sys
import h5py, numpy as np
from make_runs import BOXES


def weights(o, h, n, half, mirrored):
    """4th-order (Gregory) weights for the integral over |x| <= half, zero outside; with the mirror plane z = 0: over 0 <= z <= half, twice."""
    x = o + h * np.arange(n); lo = 0.0 if mirrored else -half; m = (x > lo - h / 4) & (x < half + h / 4); w = np.where(m, h, 0.0); i = np.flatnonzero(m)
    assert abs(x[i[0]] - lo) < 1e-6 and abs(x[i[-1]] - half) < 1e-6, "the box's edge is not on the points"
    for k, c in enumerate((3 / 8, 7 / 6, 23 / 24)):
        w[i[-1 - k]] *= c
        if not mirrored: w[i[k]] *= c
    if mirrored: w[i[0]] *= 0.5; w *= 2
    return w


def measure(get, box):
    """get(level, name) -> array [z, y, x]; box(level) -> origin, spacing. Gives number, amplitude, centroid."""
    number = 0.0; levels = sorted(BOXES)
    for l in [0] + levels:
        o, h = box(l); g = {k: get(l, "g" + k) for k in ("xx", "xy", "xz", "yy", "yz", "zz")}
        det = g["xx"] * (g["yy"] * g["zz"] - g["yz"] ** 2) - g["xy"] * (g["xy"] * g["zz"] - g["yz"] * g["xz"]) + g["xz"] * (g["xy"] * g["yz"] - g["yy"] * g["xz"])
        rho = -4 * np.sqrt(det) * (get(l, "phi1") * get(l, "Kphi2") - get(l, "phi2") * get(l, "Kphi1")); n = rho.shape
        for half, sign in ((BOXES.get(l, (192.0,) * 3), 1), (BOXES.get(l + 1), -1)):
            if half: number += sign * np.einsum("k,j,i,kji->", *[weights(o[a], h, n[2 - a], half[a], a == 2) for a in (2, 1, 0)], rho)
    top = max(BOXES); s = lambda l: 2 * (get(l, "phi1") ** 2 + get(l, "phi2") ** 2); amplitude = np.sqrt(s(top).max())
    o, h = box(2); w = s(2); n = w.shape; z, y, x = np.meshgrid(*[o[a] + h * np.arange(n[2 - a]) for a in (2, 1, 0)], indexing="ij")
    keep = (w > 1e-4 * w.max()) & (z > -h / 4) & (abs(x) < 48 + h / 4) & (abs(y) < 48 + h / 4); w = np.where(keep, w, 0) * np.where(z > h / 4, 2, 1)
    return number, amplitude, (w * x).sum() / w.sum(), (w * y).sum() / w.sum(), 0.0


def main(folder, out):
    names = ["gxx", "gxy", "gxz", "gyy", "gyz", "gzz", "phi1", "phi2", "Kphi1", "Kphi2"]; F = {v: h5py.File(f"{folder}/{v}.h5", "r") for v in names}; index = {}
    for v in names:
        for k in F[v]:
            m = re.search(r"it=(\d+) tl=0(?: m=0)? rl=(\d+)( c=\d+)?$", k)
            if m:
                assert m[3] in (None, " c=0") and (v, int(m[1]), int(m[2])) not in index, "one process per run is needed: the boxes are cut into pieces"
                index[v, int(m[1]), int(m[2])] = k
    rows = []; bad = None
    for it in sorted({i for _, i, _ in index}):
        if any((v, it, l) not in index for v in names for l in range(5)): bad = f"# output {it} is not complete"; break
        d = lambda l, v: F[v][index[v, it, l]]; row = measure(lambda l, v: d(l, v)[()], lambda l: (d(l, "gxx").attrs["origin"], float(d(l, "gxx").attrs["delta"][0])))
        if not np.isfinite(row).all(): bad = f"# not finite at iteration {it}"; break
        rows.append((float(d(0, "gxx").attrs["time"]), *row))
    with open(out, "w") as f:
        f.write("t,number,amplitude,x,y,z\n"); f.writelines(",".join(f"{q:.10f}" for q in r) + "\n" for r in rows)
        if bad: f.write(bad + "\n")


if __name__ == "__main__": main(*sys.argv[1:3])
