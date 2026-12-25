"""Paths, waves, energy and final hole of both codes (../PLAN.md, section 4).

    waves.py OURS.h5 THEIR_FOLDER --h 2.4 --out THEIRS.h5 [--factor F]

Writes their modes in our file's form, turned from x to z, so that soft-checks/tools/headon_energy.py reads both. Turning: a wave
with m = 0 about z is, about x, d(l, m) times it: l = 2: -1/2 (m = 0), sqrt(3/8) (m = +-2); l = 4: 3/8 (m = 0). l = 2 is taken from
m = 0, and m = 2 gives it a second time (told as a check). F: the constant between their Psi4 and ours, found by psi4.py from
their saved fields, never from this comparison.
"""
import argparse, glob, os, re, sys
import h5py, numpy as np
from scipy.interpolate import CubicSpline

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "soft-checks", "tools"))
from headon_energy import energy

PUBLISHED = 5.39e-4


def table(path):
    head = open(path).readline().split()
    d = np.atleast_2d(np.loadtxt(path))
    return {re.sub(r"^\d+:", "", c): d[:, i] for i, c in enumerate(head[1:])}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("ours")
    ap.add_argument("theirs")
    ap.add_argument("--h", type=float, required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--factor", type=float, default=1.0)
    a = ap.parse_args()
    s = a.h / 64
    f = h5py.File(a.ours)
    k = f["track"]
    t = k["t"][:]
    p = table(os.path.join(a.theirs, "ho.puncture_0.txt"))
    print("half the distance of the holes:  t, ours, theirs, difference of the whole distance")
    o, q = CubicSpline(t, (k["z1"][:] - k["z2"][:]) / 2), CubicSpline(p["time"], p["x"])
    for x in np.arange(3, min(t[-1], p["time"][-1]), 3):
        print(f"  {x:5.1f} {o(x):9.5f} {q(x):9.5f} {2 * (o(x) - q(x)):+9.5f}")
        if q(x) < 0.1:
            break
    w = {}
    for path in glob.glob(os.path.join(a.theirs, "wave_r*.txt")):
        w[float(re.search(r"wave_r([\d.]+)\.txt", path).group(1))] = table(path)
    radii = sorted(w)
    end = min(f["waves"]["t"][-1], min(w[r]["time"][-1] for r in radii))
    n = int((f["waves"]["t"][:] <= end + 1e-9).sum())
    tt = f["waves"]["t"][:n]
    print("Psi4, l = 2 and 4, m = 0 about the line of the holes, to t =", end)
    print("    r  l  largest ours  largest theirs  ratio   rest after the best factor   from m = 2 over from m = 0")
    with h5py.File(a.out, "w") as g:
        gw = g.create_group("waves")
        gw["t"] = tt
        for r in radii:
            for l, d in ((2, -0.5), (4, 0.375)):
                y = CubicSpline(w[r]["time"], w[r][f"l={l}-m=0-Re"], extrapolate=True)(tt) / d * a.factor
                gw[f"r{r:g}_l{l}m0_re"] = y
                x = f["waves"][f"r{r:g}_l{l}m0_re"][:n]
                late = tt > r + 20
                if late.sum() < 10:
                    continue
                c = float(np.dot(x[late], y[late]) / np.dot(y[late], y[late])) if late.any() else np.nan
                rest = np.sqrt(np.sum((x - c * y)[late] ** 2) / np.sum(x[late] ** 2)) if late.any() else np.nan
                other = ""
                if l == 2:
                    y2 = CubicSpline(w[r]["time"], w[r]["l=2-m=2-Re"])(tt) / np.sqrt(0.375) * a.factor
                    other = f"{np.dot(y2[late], y[late]) / np.dot(y[late], y[late]):.4f}"
                print(f"  {r:3g} {l:2d}  {np.abs(x[late]).max():.4e}    {np.abs(y[late]).max():.4e}    {c:+.4f}   {rest:.4f}   {other}")
        for p2 in glob.glob(os.path.join(a.theirs, "ho.horizon_summary_0.txt")):
            h = table(p2)
            if "mass_irr" in h and len(h["time"]):
                gh = g.create_group("horizon")
                gh["t"], gh["M_irr"] = h["time"], h["mass_irr"]
    if end > 150:
        cut = a.out + ".ours_same_times.h5"
        with h5py.File(cut, "w") as g:
            for name in f["waves"]:
                if re.match(r"(t|r[\d.]+_l[24]m0_re)$", name):
                    g[f"waves/{name}"] = f["waves"][name][:n]
        for name, path in (("ours", cut), ("theirs", a.out)):
            e = energy(path)
            print(name, "energy over the published value:", f"{e['E_inf'] / PUBLISHED:.4f}", "second order", f"{e['E_order2'] / PUBLISHED:.4f}", "at the spheres", [round(x / PUBLISHED, 4) for x in e["E_at_radii"]])
        for name, h in (("ours", f[next(x for x in f if x.startswith("horizon"))]), ("theirs", h5py.File(a.out).get("horizon"))):
            if h is not None:
                sel = (h["t"][:] >= 100) & (h["t"][:] <= 180) & np.isfinite(h["M_irr"][:]) & (h["M_irr"][:] > 0)
                m = h["M_irr"][:][sel]
                print(name, "final hole, M_irr from t = 100 to 180:", f"{m.min():.5f} to {m.max():.5f} ({len(m)} outputs); missing {0.99946 - m.min():.5f}" if len(m) else "none found")


if __name__ == "__main__":
    main()
