"""Lapse, chi and K of both codes in the plane through the holes, point by point (../PLAN.md, section 4).

    compare.py OURS_FIELDS THEIR_FOLDER --h 2.4 [--csv OUT.csv] [--until T] [--places T]

OURS_FIELDS: <name>_fields of our run (plane xz, the holes along z). THEIR_FOLDER: GR-Athena++'s ho.out2.*.athdf (first plane
of cells above the mirror, the holes along x). Relative to the holes the points of the finest level are at the same places in
both; ours lie half a finest cell nearer to the grid's origin. Coarser levels: same comparison after cubic interpolation in
theirs, on circles of radius 25 to 45. On the finest level a point counts where both codes hold it at the finest spacing.
"""
import argparse, glob, os
import h5py, numpy as np

NAMES = ("alpha", "chi", "K")
MARKS = (1e-4, 1e-3, 1e-2)


def ours(path):
    """time, {level: [(origin along, origin across, fields[3, along, across])]}; coordinates relative to the collision's centre"""
    with h5py.File(path) as f:
        out = {}
        for k, g in f.items():
            o, h = g.attrs["origin_xyz"], float(g.attrs["spacing"])
            a = np.stack([g[n][:, 0, :] for n in NAMES])  # [z, x] or [x, z]: settled by the test at t = 0
            out.setdefault(int(k[5 : k.index("_")]), []).append((o[2], o[0], h, a))
        return float(f.attrs["time"]), out


def theirs(path):
    with h5py.File(path) as f:
        have = [n.decode().split(".")[-1] for n in f.attrs["VariableNames"]]
        q = f["hydro"]
        g = 3  # its files hold the cells borrowed from the neighbouring blocks, three on each side
        pick = [have.index(n) for n in ("alpha", "chi", "Khat", "Theta")]
        d = np.stack([q[i][:, 0, g:-g, g:-g] for i in pick])  # [var, block, y, x]
        d = np.stack([d[0], d[1], d[2] + 2 * d[3]])
        return float(f.attrs["Time"]), f["Levels"][:], f["x1v"][:, g:-g], f["x2v"][:, g:-g], d


def finest(lev, x, y, d, h0):
    """their finest level as one array: [var, along, across], with NaN where there is none; index 0 at -(size/2 - 1/2) h"""
    top = lev.max()
    h = h0 / 2**top
    n = 2 * int(round(12 / h))
    out = np.full((3, n, n // 2), np.nan)
    for b in np.nonzero(lev == top)[0]:
        i = np.rint(x[b] / h + n / 2 - 0.5).astype(int)
        j = np.rint(y[b] / h + n / 4 - 0.5).astype(int)
        out[:, i[0] : i[-1] + 1, j[0] : j[-1] + 1] = d[:, b].transpose(0, 2, 1)
    return out, h


def at(lev, x, y, d, px, py):
    """their fields at points, by cubic (Lagrange) interpolation inside the finest block that holds the point"""
    out = np.full((3, len(px)), np.nan)
    order = np.argsort(-lev)
    for p in range(len(px)):
        for b in order:
            hx = x[b, 1] - x[b, 0]
            if abs(px[p] - x[b].mean()) <= hx * x.shape[1] / 2 and abs(py[p] - y[b].mean()) <= hx * x.shape[1] / 2:
                w = []
                for c, v in ((x[b], px[p]), (y[b], py[p])):
                    s = min(max(int(np.floor((v - c[0]) / hx)) - 1, 0), len(c) - 4)
                    n = c[s : s + 4]
                    w.append((s, np.array([np.prod([(v - n[j]) / (n[i] - n[j]) for j in range(4) if j != i]) for i in range(4)])))
                out[:, p] = np.einsum("vji,j,i->v", d[:, b, w[1][0] : w[1][0] + 4, w[0][0] : w[0][0] + 4], w[1][1], w[0][1])
                break
    return out


def on_circle(levels, r, n=48):
    """our grid points next to a circle of radius r (on the finest level that holds them), with their values"""
    P, V = [], []
    for t in 2 * np.pi * (np.arange(n) + 0.5) / n:
        for l in sorted(levels, reverse=True):
            for oz, ox, h, a in levels[l]:
                i, j = int(round((r * np.cos(t) - oz) / h)), int(round((r * np.sin(t) - ox) / h))
                if 3 <= i < a.shape[1] - 3 and 3 <= j < a.shape[2] - 3:
                    P.append((oz + i * h, ox + j * h))
                    V.append(a[:, i, j])
                    break
            else:
                continue
            break
    return np.array(P), np.array(V).T


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("ours")
    ap.add_argument("theirs")
    ap.add_argument("--h", type=float, required=True)
    ap.add_argument("--csv")
    ap.add_argument("--until", type=float, default=1e9)
    ap.add_argument("--places", type=float, nargs="*", default=[])
    a = ap.parse_args()
    s = a.h / 64
    T = {}
    for p in sorted(glob.glob(os.path.join(a.theirs, "ho.out2.*.athdf"))):
        with h5py.File(p) as f:
            T[round(float(f.attrs["Time"]), 3)] = p
    first, rows = {}, []
    for p in sorted(glob.glob(os.path.join(a.ours, "*.h5"))):
        t, lv = ours(p)
        if t > a.until or round(t, 3) not in T:
            continue
        _, lev, x, y, d = theirs(T[round(t, 3)])
        F, h = finest(lev, x, y, d, a.h)
        n, row, worst = F.shape[1], [t], {}
        for region in ("outer", "inner"):  # chi above 0.05, and below
            worst[region] = np.zeros(3), np.zeros((3, 2))
        for oz, ox, hh, q in lv[max(lv)]:
            assert abs(hh - h) < 1e-9
            q = q[:, 3:-3, 3:-3]  # the outermost points are filled from the next level
            i = int(round((oz + 3 * h - s) / h + n / 2 - 0.5))
            j = int(round((ox + 3 * h - s) / h + n / 4 - 0.5))
            assert abs(oz + 3 * h - s - (i + 0.5 - n / 2) * h) < 1e-6 and abs(ox + 3 * h - s - (j + 0.5 - n / 4) * h) < 1e-6
            w = F[:, i : i + q.shape[1], j : j + q.shape[2]]
            m = np.abs(q - w)
            for region, sel in (("outer", w[1] > 0.05), ("inner", w[1] <= 0.05)):
                for v in range(3):
                    e = np.where(sel & np.isfinite(m[v]), m[v], 0)
                    k = np.unravel_index(e.argmax(), e.shape)
                    if e[k] > worst[region][0][v]:
                        worst[region][0][v] = e[k]
                        worst[region][1][v] = ((i + k[0] + 0.5 - n / 2) * h, (j + k[1] + 0.5 - n / 4) * h)
            if t == 0:
                rel = np.abs(q[:2] / w[:2] - 1)[:, w[1] > 1e-4]
                print(f"t = 0, box at {oz:g}: largest relative difference of lapse {rel[0].max():.2e}, chi {rel[1].max():.2e} ({rel.shape[1]} points)")
        for region in worst:
            for v in range(3):
                row.append(worst[region][0][v])
                for mark in MARKS:
                    if worst[region][0][v] > mark:
                        first.setdefault((region, NAMES[v], mark), (t, *worst[region][1][v]))
        for r in (12, 25, 35, 45, 80):
            P, V = on_circle(lv, r)
            W = at(lev, x, y, d, P[:, 0] - s, P[:, 1] - s)
            row += list(np.nanmax(np.abs(V - W), 1))
            for v in range(3):
                for mark in MARKS:
                    if row[-3 + v] > mark:
                        first.setdefault((f"r={r}", NAMES[v], mark), (t, *P[np.nanargmax(np.abs(V[v] - W[v]))]))
        rows.append(row)
    head = "t," + ",".join(f"{n}_{r}" for r in ("outer", "inner", "r12", "r25", "r35", "r45", "r80") for n in NAMES)
    if a.csv:
        np.savetxt(a.csv, rows, delimiter=",", header=head, comments="", fmt="%.6g")
    print("largest differences; outer: chi > 0.05 on the finest level, inner: the rest of it; r = 12 to 80: on circles")
    print("    t " + "".join(f"| {r:>7}: lapse  chi     K     " for r in ("outer", "inner", "r=12", "r=25", "r=35", "r=45", "r=80")))
    for row in rows[:: max(1, len(rows) // 25)]:
        print(f"{row[0]:6.2f}" + "".join(" |  " + " ".join(f"{q:.1e}" for q in row[1 + 3 * k : 4 + 3 * k]) for k in range(7)))
    print("first passing (time; place along, across the line of the holes):")
    for (region, name, mark), (t, u, w) in sorted(first.items(), key=lambda q: (q[1][0], q[0])):
        print(f"  {region:6} {name:6} {mark:g}: t = {t:g} at ({u:.3f}, {w:.3f})")


if __name__ == "__main__":
    main()
