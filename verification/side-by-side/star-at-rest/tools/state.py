"""The whole state of GR-Athena++'s star in the form of our OUT.all (example star_side_by_side, all=1): state.py FOLDER OUT.all --h 0.5 --half 24

FOLDER holds star.out2 (hydro.prim), star.out3 (geom.z4c) and star.out5 (hydro.cons). Its cube is cut to the octant x, y, z > 0
(first point at h/2, x slowest). Per time: t, then for each point the 22 fields of Z4cGrid, D, S_i, tau (times sqrt gamma), rho,
v^i, p. The largest differences between the octants, with their signs, are printed: the octant stands for the cube only if they are small.
Its own names are changed into ours, no number except v^i = u^i / W.
"""
import argparse, glob, os, re, sys
import numpy as np, h5py
from compare import cube

S6 = ("xx", "xy", "xz", "yy", "yz", "zz")
Z4C = ["chi", *("g" + c for c in S6), "Khat", *("A" + c for c in S6), "Theta", *("Gam" + c for c in "xyz"), "alpha", *("beta" + c for c in "xyz")]


def names(path):
    with h5py.File(path) as f:
        return [n.decode() for n in f.attrs["VariableNames"]]


def pick(have, want):
    """The one name in `have` that ends in .want or is want."""
    r = [n for n in have if n == want or n.split(".")[-1] == want]
    if len(r) != 1:
        sys.exit(f"{want}: {len(r)} names in {have}")
    return r[0]


def main():
    p = argparse.ArgumentParser(); p.add_argument("folder"); p.add_argument("out"); p.add_argument("--h", type=float, default=0.5); p.add_argument("--half", type=float, default=24)
    a = p.parse_args(); m = round(a.half / a.h)
    sets = [sorted(glob.glob(os.path.join(a.folder, f"*.{t}.*.athdf"))) for t in ("out2", "out3", "out5")]
    if not sets[0] or len({len(s) for s in sets}) != 1:
        sys.exit(f"not as many files of each kind: {[len(s) for s in sets]}")
    # parity of the 32 numbers under x -> -x, y -> -y, z -> -z
    par = np.ones((32, 3))
    for b in (1, 8):
        for i, c in enumerate(S6):
            for k, x in enumerate("xyz"): par[b + i, k] = (-1) ** c.count(x)
    for b in (15, 19, 23, 28): par[b : b + 3] = 1 - 2 * np.eye(3)
    worst = np.zeros(32)
    with open(a.out, "wb") as f:
        for prim, z4c, cons in zip(*sets):
            hp, hz, hc = names(prim), names(z4c), names(cons)
            t, z = cube(z4c, [pick(hz, n) for n in Z4C], m, a.h)
            tp, q = cube(prim, [pick(hp, n) for n in ("rho", "util_u_1", "util_u_2", "util_u_3", "p")], m, a.h)
            tc, u = cube(cons, [pick(hc, n) for n in ("D", "S_d_1", "S_d_2", "S_d_3", "tau")], m, a.h)
            assert t == tp == tc, (t, tp, tc)
            g, v = z[1:7], q[1:4]
            w2 = g[0] * v[0] ** 2 + g[3] * v[1] ** 2 + g[5] * v[2] ** 2 + 2 * (g[1] * v[0] * v[1] + g[2] * v[0] * v[2] + g[4] * v[1] * v[2])
            q[1:4] = v / np.sqrt(1 + w2 / z[0])
            s = np.concatenate([z, u, q])
            o = s[:, m:, m:, m:]
            for k in range(3):
                d = np.flip(s, k + 1) * par[:, k, None, None, None] - s
                worst = np.maximum(worst, abs(d).max((1, 2, 3)))
            f.write(np.concatenate([[t], np.moveaxis(o, 0, -1).ravel()]).astype("<f8").tobytes())
    print("octants differ by at most", " ".join(f"{x:.1e}" for x in worst))


if __name__ == "__main__":
    main()
