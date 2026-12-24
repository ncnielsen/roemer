"""Two codes, one star, the same points: read both outputs, compare them point by point (PLAN.md, section 8).

    compare.py OURS.snap THEIR_FOLDER --h 0.5 --half 24 [--edge 22] [--csv OUT.csv] [--window 800 1000]

OURS.snap is written by the example star_side_by_side. THEIR_FOLDER holds GR-Athena++'s star.out2.*.athdf (hydro.prim) and
star.out3.*.athdf (geom.z4c), cell-centred, one level. Both are reduced by the same functions to one octant (x slowest, first
point at h/2) of rho, p, W v^i, alpha, chi. Their whole cube is read; the largest difference between its octants is printed.
"""
import argparse, glob, os, sys
import numpy as np

K, FIELDS = 100.0, ("rho", "p", "ux", "uy", "uz", "alpha", "chi")
LEVELS = (1e-5, 1e-4, 1e-3)


def ours(path, m):
    """{t: fields[7, m, m, m]}; a time written twice (after a restart) counts once, the last one."""
    a = np.memmap(path, "<f8", "r")
    row = 1 + 8 * m**3
    if len(a) % row:
        print(f"note: {path} ends in the middle of a record; the rest is left out", file=sys.stderr)
    out = {}
    for r in range(len(a) // row):
        b = a[r * row : (r + 1) * row]
        out[round(float(b[0]), 6)] = b[1:].reshape(m, m, m, 8)

    def get(t):
        q = np.moveaxis(np.array(out[t]), -1, 0)
        w = 1 / np.sqrt(1 - (q[2:5] ** 2).sum(0) / q[6])
        return np.stack([q[0], q[1], *(w * q[2:5]), q[5], q[6]])

    return sorted(out), get


def cube(path, names, m, h):
    """The named variables of an athdf file on the full cube [x, y, z], without ghost zones."""
    import h5py

    with h5py.File(path) as f:
        have = [n.decode() for n in f.attrs["VariableNames"]]
        q = f["hydro"]
        x = [np.rint(f[f"x{a}v"][:] / h + m - 0.5).astype(int) for a in (1, 2, 3)]
        off = max(abs(f[f"x{a}v"][:] / h + m - 0.5 - x[a - 1]).max() for a in (1, 2, 3))
        if off > 1e-6:
            sys.exit(f"{path}: its points are not ours ({off:.2g} of a spacing off)")
        out = np.full((len(names), 2 * m, 2 * m, 2 * m), np.nan)
        for b in range(q.shape[1]):
            s = [(i >= 0) & (i < 2 * m) for i in (x[0][b], x[1][b], x[2][b])]
            # a block's ghost zones overlap its neighbours: only its own cells are taken
            n = len(x[0][b])
            own = f.attrs["RootGridSize"][0] // round(q.shape[1] ** (1 / 3))
            g = (n - own) // 2
            for k in range(3):
                s[k][:g] = False
                s[k][n - g :] = False
            for v, name in enumerate(names):
                d = q[have.index(name), b]  # [z, y, x]
                out[(v, *np.ix_(x[0][b][s[0]], x[1][b][s[1]], x[2][b][s[2]]))] = d[np.ix_(s[2], s[1], s[0])].transpose(2, 1, 0)
        if np.isnan(out).any():
            sys.exit(f"{path}: points missing or not finite")
        return round(float(f.attrs["Time"]), 6), out


def theirs(folder, m, h):
    import h5py

    def times(tag):
        r = {}
        for p in sorted(glob.glob(os.path.join(folder, f"*.{tag}.*.athdf"))):
            with h5py.File(p) as f:
                r[round(float(f.attrs["Time"]), 6)] = p
        return r

    a, b = times("out2"), times("out3")

    def get(t):
        q = cube(a[t], ["hydro.prim." + n for n in ("rho", "p", "util_u_1", "util_u_2", "util_u_3")], m, h)[1]
        z = cube(b[t], ["geom.z4c.alpha", "geom.z4c.chi"], m, h)[1]
        full = np.concatenate([q, z])
        o = full[:, m:, m:, m:]
        asym = 0.0
        for ax in range(3):
            f = np.flip(full, ax + 1)[:, m:, m:, m:].copy()
            f[2 + ax] *= -1
            asym = max(asym, abs(f[0] - o[0]).max() / o[0].max(), abs(f[5] - o[5]).max())
        return o, asym

    return sorted(set(a) & set(b)), get


def numbers(q, h, edge, rho0):
    """The quantities of section 8 for one state."""
    m = q.shape[1]
    x = (np.arange(m) + 0.5) * h
    r = np.sqrt(x[:, None, None] ** 2 + x[None, :, None] ** 2 + x[None, None, :] ** 2)
    rho, p, u, al, chi = q[0], q[1], q[2:5], q[5], q[6]
    w = np.sqrt(1 + (u**2).sum(0) / chi)
    shell = abs(r - edge) < h / 2
    line, rl = np.log(np.maximum(rho[:, 0, 0], 1e-300) / (0.1 * rho0)), r[:, 0, 0]
    i = int(np.argmax(line < 0))
    f = line[i - 1] / (line[i - 1] - line[i])
    areal = (1 - f) * rl[i - 1] / np.sqrt(chi[i - 1, 0, 0]) + f * rl[i] / np.sqrt(chi[i, 0, 0])
    skin = (rho > 1e-8) & (rho < 1e-5)
    return dict(
        rho_c=rho[0, 0, 0], alpha_c=al[0, 0, 0], alpha_edge=al[shell].mean(), entropy_c=p[0, 0, 0] / (K * rho[0, 0, 0] ** 2), areal=areal,
        mass=8 * h**3 * (rho * w / chi**1.5).sum(), skin=8 * h**3 * (rho[skin] * w[skin] / chi[skin] ** 1.5 * np.sqrt((u[:, skin] ** 2).sum(0) / chi[skin])).sum(),
    )


def main():
    a = argparse.ArgumentParser()
    a.add_argument("ours"), a.add_argument("theirs")
    a.add_argument("--h", type=float, required=True), a.add_argument("--half", type=float, required=True)
    a.add_argument("--edge", type=float), a.add_argument("--csv"), a.add_argument("--window", type=float, nargs=2)
    a = a.parse_args()
    m, edge = round(a.half / a.h), a.edge or a.half - 2
    (ta, ga), (tb, gb) = ours(a.ours, m), theirs(a.theirs, m, a.h)
    ts = [t for t in ta if t in set(tb)]
    if not ts or ts[0] != 0:
        sys.exit("no common start at t = 0")
    x = (np.arange(m) + 0.5) * a.h
    first, rows, rho0, asym = {}, [], None, 0.0
    for t in ts:
        A, (B, s) = ga(t), gb(t)
        asym = max(asym, s)
        rho0 = rho0 or A[0].max()
        na, nb = numbers(A, a.h, edge, rho0), numbers(B, a.h, edge, rho0)
        d = dict(rho=abs(A[0] - B[0]) / rho0, alpha=abs(A[5] - B[5]) / A[5, 0, 0, 0], momentum=np.sqrt(((A[0] * A[2:5] - B[0] * B[2:5]) ** 2).sum(0)) / rho0)
        for k, v in d.items():
            i = np.unravel_index(v.argmax(), v.shape)
            for l in LEVELS:
                if v[i] > l and (k, l) not in first:
                    first[k, l] = (t, float(np.sqrt(sum(x[j] ** 2 for j in i))))
        if t == 0:
            in_star = A[0] > 1e-6
            print(f"t = 0: largest relative difference of rho where rho > 1e-6: {abs(B[0] / A[0] - 1)[in_star].max():.3e}; of alpha: {abs(B[5] / A[5] - 1).max():.3e}; of chi: {abs(B[6] / A[6] - 1).max():.3e}")
        rows.append([t] + [z[k] for k in na for z in (na, nb)] + [v.max() for v in d.values()])
    head = ["t"] + [f"{k}_{w}" for k in na for w in ("ours", "theirs")] + ["max_d_rho", "max_d_alpha", "max_d_momentum"]
    rows = np.array(rows)
    if a.csv:
        np.savetxt(a.csv, rows, delimiter=",", header=",".join(head), comments="", fmt="%.10g")
    e = rows[-1]
    print(f"{len(ts)} common times, t = 0 to {ts[-1]:g}; largest difference between their octants (rho/rho_c, alpha): {asym:.2e}")
    w = a.window or (ts[-1], ts[-1])
    sel = (rows[:, 0] >= w[0]) & (rows[:, 0] <= w[1])
    print(f"relative change from t = 0 to the mean over t = {w[0]:g} to {w[1]:g} ({sel.sum()} outputs)      ours        theirs")
    for i, k in enumerate(na):
        c = [rows[sel, j].mean() / rows[0, j] - 1 if k != "skin" else rows[sel, j].mean() for j in (1 + 2 * i, 2 + 2 * i)]
        print(f"  {k:10s}{' (value)' if k == 'skin' else '':8s} {c[0]:+.4e}  {c[1]:+.4e}")
    print("largest difference at the last time: " + ", ".join(f"{k} {v:.2e}" for k, v in zip(("rho", "alpha", "momentum"), e[-3:])))
    print("first time (and radius) where the largest difference passes 1e-5, 1e-4, 1e-3 of the central value:")
    for k in ("rho", "alpha", "momentum"):
        print(f"  {k:9s}" + "  ".join(f"t = {first[k, l][0]:g} (r = {first[k, l][1]:.1f})" if (k, l) in first else "never" for l in LEVELS))


if __name__ == "__main__":
    main()
