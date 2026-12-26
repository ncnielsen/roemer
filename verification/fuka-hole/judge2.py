"""Judges the runs of PLAN.md, section 6, once: judge2.py FOLDER, which holds coarse.h5, fine.h5, filling-5.h5 of runs-2.
Every point is read on the level of spacing 0.048 (coarse) and 0.032 (fine): `level = 8` in the run files."""
import os, sys
import h5py, numpy as np

M0, J0, MADM = 0.878233, 0.84, 1.00616


def read(folder, name):
    f = h5py.File(os.path.join(folder, name + ".h5"), "r")
    w, c = f["waves"], f["constraints"]
    # in the run files' order: level = 7, 8, 6, counted from 1 (PLAN.md, 6.1): the one of spacing 0.048 and 0.032 is read
    names = sorted((k for k in f if k.startswith("horizon")), key=lambda k: int(k.split("_")[1]))
    assert len(names) == 3, names
    h = f[names[1]]
    t = h["t"][:]
    m, j = np.abs(h["M_irr"][:]), np.abs(h["J_akv"][:])
    start = (abs(float(f[names[1]]["M_irr"][0])), abs(float(f[names[1]]["J_akv"][0])))
    bad = ~np.isfinite(m) | (m == 0) | ~np.isfinite(j)
    return dict(start=start, t=t, m=np.where(bad, np.nan, m), j=np.where(bad, np.nan, j), wt=w["t"][:], w=w["r30_l2m0_re"][:], ct=c["t"][:], H=c["H_rms"][:])


def same(a, b, k):
    assert len(a[k]) == len(b[k]) and np.allclose(a[k], b[k], atol=1e-9), "outputs at other times"


def most(x):
    """The largest value, infinite if one is missing."""
    return float("inf") if np.isnan(x).any() else float(np.max(x))


def against(a, b):
    for k in ("t", "wt", "ct"):
        same(a, b, k)
    late = a["ct"] >= 5
    return (most(abs(b["m"] / a["m"] - 1)), most(abs(b["j"] / a["j"] - 1)), most(abs(b["w"] - a["w"])) / most(abs(a["w"])), most(abs(b["H"] / a["H"] - 1)[late]))


def judge(r):
    c, f = r["coarse"], r["fine"]
    out = []
    say = lambda k, ok, text: out.append((k, bool(ok), text))
    for n, x in (("coarse", c), ("fine", f)):
        em, ej = abs(x["start"][0] / M0 - 1), abs(x["start"][1] / J0 - 1)
        say("a", em <= 5e-4 and ej <= 1e-3, f"{n}: at the start M_irr off by {em:.2e} (5e-4), J by {ej:.2e} (1e-3)")
    dc, df = most(abs(c["j"] / J0 - 1)), most(abs(f["j"] / J0 - 1))
    say("b", df <= 5e-3, f"fine: J off by at most {df:.2e} (5e-3)")
    say("b", df < dc or max(df, dc) < 5e-4, f"J, largest departure: coarse {dc:.2e}, fine {df:.2e}")
    drop = most(1 - f["m"] / np.maximum.accumulate(f["m"]))
    mch = most(np.sqrt(f["m"] ** 2 + f["j"] ** 2 / (4 * f["m"] ** 2)))
    say("c", drop <= 5e-4, f"fine: M_irr falls by at most {drop:.2e} (5e-4)")
    say("c", mch <= MADM * 1.001, f"fine: largest mass {mch:.5f} (at most {MADM * 1.001:.5f})")
    for k, (v, lim) in zip(("M_irr", "J", "wave", "H_rms"), zip(against(c, r["filling-5"]), (2e-4, 5e-4, 1e-2, 0.1))):
        say("d", v <= lim, f"filling of order 5 against 6: {k} differs by {v:.2e} ({lim:g})")
    return out


if __name__ == "__main__":
    runs = {n: read(sys.argv[1], n) for n in ("coarse", "fine", "filling-5")}
    result = judge(runs)
    for k, ok, text in result:
        print(k, "met   " if ok else "MISSED", text)
    print("VERDICT:", "passed" if all(ok for _, ok, _ in result) else "failed")
    print("Reported, not judged:")
    for n in ("coarse", "fine"):
        x = runs[n]
        print(f"   {n}: M_irr {x['m'][0]:.6f} to {x['m'][-1]:.6f}, J {x['j'][0]:.6f} to {x['j'][-1]:.6f}, largest wave {abs(x['w']).max():.2e}, H_rms at the end {x['H'][-1]:.2e}")
