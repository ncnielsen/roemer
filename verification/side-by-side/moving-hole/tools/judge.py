"""The moving excised hole in both codes, one set of criteria, by ../PLAN.md, section 8: judge.py FOLDER     (needs h5py)

FOLDER holds spectre/<speed>_<grid>/Reductions.h5 and roemer/<speed>_<grid>.h5. Ends with 0 if there is an answer (also "no answer: the gate"), 2 if a run is missing."""
import os
import sys

import numpy as np

SPEEDS, GRIDS = ("rest", "v02", "v05", "v1"), ("coarse", "fine")
END, QUIET, MASS = 50.0, 2.0, 0.05
EARLY, LATE = (25.0, 35.0), (40.0, 50.0)                       # the horizon's coordinate radius has settled by 25


def spectre(path):
    """(times, gauge constraint near the hole, times of the horizon, its mass)"""
    import h5py

    def table(name):
        d = f[name + ".dat"]
        legend = [n.decode() if isinstance(n, bytes) else str(n) for n in d.attrs["Legend"]]
        y = d[()]
        return legend, y[np.argsort(y[:, 0], kind="stable")]
    with h5py.File(path) as f:
        L, y = table("Near")
        c = y[:, next(i for i, n in enumerate(L) if "GaugeConstraint" in n)]
        L, z = table("ApparentHorizon")
        return y[:, 0], c, z[:, 0], z[:, next(i for i, n in enumerate(L) if "IrreducibleMass" in n)]


def roemer(path):
    import h5py
    with h5py.File(path) as f:
        c, z = f["constraints"], f["horizon"]
        found = z["found"][()] > 0.5
        return c["t"][()], c["gh_constraint"][()], z["t"][()][found], z["irreducible_mass"][()][found]


READ = {"spectre": (spectre, "Reductions.h5"), "roemer": (roemer, None)}


def path(folder, code, s, g):
    return f"{folder}/spectre/{s}_{g}/Reductions.h5" if code == "spectre" else f"{folder}/roemer/{s}_{g}.h5"


def look(run):
    """{last, stable, growth, late, mass}: last finite time; whether END was reached; late over early constraint; its late mean; largest |mass - 1| late (inf: no horizon)"""
    t, c, tz, m = run
    good = np.isfinite(c)
    last = float(t[-1] if good.all() else t[max(int(np.argmin(good)) - 1, 0)])
    mean = lambda w: c[(t >= w[0]) & (t <= w[1])].mean() if ((t >= w[0]) & (t <= w[1])).any() else np.nan
    w = (tz >= LATE[0]) & (tz <= LATE[1])
    late = mean(LATE)
    return {"last": last, "stable": bool(good.all() and last >= END - 1e-6), "growth": late / mean(EARLY), "late": late, "mass": float(abs(m[w] - 1).max()) if w.any() else np.inf}


def stands(q):
    return q["stable"] and q["growth"] <= QUIET and q["mass"] <= MASS


def state(looks):
    """"gate", "stands" or "fails" for one code; looks[speed, grid] = look(...)"""
    if not all(stands(looks["rest", g]) for g in GRIDS):
        return "gate"
    return "stands" if all(stands(q) for q in looks.values()) else "fails"


def answer(theirs, ours):
    if "gate" in (theirs, ours):
        who = " and ".join(n for n, q in (("SpECTRE", theirs), ("Roemer", ours)) if q == "gate")
        return f"NO ANSWER: the hole at rest does not stand in {who}"
    return {("stands", "fails"): "SpECTRE STANDS, ROEMER DOES NOT: the miss is ours", ("stands", "stands"): "BOTH STAND: in this gauge a moving hole can be cut out in both",
            ("fails", "fails"): "BOTH FAIL: no evidence of a fault that only ours has", ("fails", "stands"): "ROEMER STANDS, SpECTRE DOES NOT: ours needs no repair in this gauge"}[theirs, ours]


def main(folder):
    missing, found = [], {}
    for code in READ:
        looks = {}
        for s in SPEEDS:
            for g in GRIDS:
                p = path(folder, code, s, g)
                if not os.path.exists(p):
                    missing.append(p)
                    continue
                q = looks[s, g] = look(READ[code][0](p))
                print(f"{code:7} {s:4} {g:6}: {'met    stable to' if q['stable'] else 'MISSED ends at'} {q['last']:.1f}M; constraint late over early {q['growth']:.2f} ({'met' if q['growth'] <= QUIET else 'MISSED'}); "
                      f"mass off by {q['mass']:.1e} ({'met' if q['mass'] <= MASS else 'MISSED'}) -> {'stands' if stands(q) else 'does not stand'}")
        if len(looks) == len(SPEEDS) * len(GRIDS):
            found[code] = state(looks)
            for s in SPEEDS:
                print(f"  reported: {code}, {s}: late constraint, coarse over fine {looks[s, 'coarse']['late'] / looks[s, 'fine']['late']:.2f}")
            only = [s for s in SPEEDS if not stands(looks[s, "coarse"]) and stands(looks[s, "fine"])]
            if only:
                print(f"  reported: {code} fails on the coarse grid only at {', '.join(only)}: perhaps too few points; a third grid would tell")
    for p in missing:
        print("not there:", p)
    if missing:
        return 2
    print("ANSWER:", answer(found["spectre"], found["roemer"]))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
