"""The moving excised hole in both codes against the exact solution, by ../PLAN.md, section 8: judge.py FOLDER [gate]     (needs h5py)

FOLDER holds spectre/<speed>_<grid>/Reductions.h5 and roemer/<speed>_<grid>.h5. With `gate` only the hole at rest is read.
Ends with 0 if there is an answer (also "no answer: the gate"), 2 if a run is missing."""
import os
import sys

import numpy as np

# Roemer's output of the metric's error (group, column), to be filled in BEFORE the first run of either code. While it is None the metric's error
# is judged in neither code, and the gauge constraint takes its place (../PLAN.md, section 8).
ROEMER_METRIC_ERROR = ("metric_error", "metric_error")

SPEEDS, GRIDS = {"rest": 0.0, "v1": 0.1}, ("coarse", "fine")
END, EARLY, LATE = 50.0, (15.0, 25.0), (40.0, 50.0)
MASS, PLACE, GROWTH, FALL, FLOOR = 0.01, 0.1, 3.0, 4.0, 1e-6
START = 1e-12                                                  # section 6 (c): SpECTRE's error of the metric at t = 0


def spectre(path):
    """{constraint, metric, mass, place}: each (times, values); place = x of the hole's centre"""
    import h5py

    def table(name, column):
        d = f[name + ".dat"]
        legend = [n.decode() if isinstance(n, bytes) else str(n) for n in d.attrs["Legend"]]
        y = d[()]
        y = y[np.argsort(y[:, 0], kind="stable")]
        return y[:, 0], y[:, next(i for i, n in enumerate(legend) if column in n)]
    with h5py.File(path) as f:
        return {"constraint": table("Near", "GaugeConstraint"), "metric": table("Near", "Error(SpacetimeMetric)"),
                "mass": table("ApparentHorizon", "IrreducibleMass"), "place": table("ControlSystems/Translation/x", "FunctionOfTime")}


def roemer(path):
    import h5py
    with h5py.File(path) as f:
        c, z = f["constraints"], f["horizon"]
        found = z["found"][()] > 0.5
        t = z["t"][()][found]
        out = {"constraint": (c["t"][()], c["gh_constraint"][()]), "mass": (t, z["irreducible_mass"][()][found]), "place": (t, z["x"][()][found])}
        if ROEMER_METRIC_ERROR:
            group, column = ROEMER_METRIC_ERROR
            out["metric"] = f[group]["t"][()], f[group][column][()]
        return out


READ = {"spectre": spectre, "roemer": roemer}


def path(folder, code, s, g):
    return f"{folder}/spectre/{s}_{g}/Reductions.h5" if code == "spectre" else f"{folder}/roemer/{s}_{g}.h5"


def within(series, w):
    t, y = series
    return y[(t >= w[0] - 1e-6) & (t <= w[1] + 1e-6)]


def look(run, speed):
    """what the criteria need of one run: last finite time, late errors of mass and place, and early and late means of the errors"""
    t, c = run["constraint"]
    good = np.isfinite(c)
    if "metric" in run:
        good &= np.isfinite(np.interp(t, *run["metric"]))
    last = float(t[-1] if good.all() else t[max(int(np.argmin(good)) - 1, 0)])
    m, p = run["mass"], run["place"]
    seen = len(m[0]) > 0 and m[0][-1] >= LATE[1] - 1 and len(within(m, LATE)) and len(within(p, LATE))
    q = {"begin": {n: float(run[n][1][0]) for n in ("constraint", "metric") if n in run}, "last": last, "stable": bool(good.all() and last >= END - 1e-6), "mass": np.inf, "place": np.inf, "early": {}, "late": {}}
    if seen:
        q["mass"] = float(abs(within(m, LATE) - 1).max())
        q["place"] = float(abs(within(p, LATE) - speed * within((p[0], p[0]), LATE)).max())
    for name in ("constraint", "metric"):
        if name in run:
            a, b = within(run[name], EARLY), within(run[name], LATE)
            q["early"][name], q["late"][name] = (float(a.mean()) if len(a) else np.inf), (float(b.mean()) if len(b) else np.inf)
    return q


def grows(q, name):
    return not (q["late"][name] <= max(GROWTH * q["early"][name], FLOOR))


def stands(q, judged):
    return q["stable"] and q["mass"] <= MASS and q["place"] <= PLACE and not any(grows(q, n) for n in judged)


def falls(coarse, fine, name):
    return bool(fine["late"][name] <= max(coarse["late"][name] / FALL, FLOOR))


def speed_stands(looks, s, judged):
    return all(stands(looks[s, g], judged) for g in GRIDS) and falls(looks[s, "coarse"], looks[s, "fine"], judged[-1])


def answer(theirs, ours):
    """each "gate", "stands" or "fails\""""
    if "gate" in (theirs, ours):
        who = " and ".join(n for n, q in (("SpECTRE", theirs), ("Roemer", ours)) if q == "gate")
        return f"NO ANSWER: the hole at rest, or the start, does not stand in {who}"
    return {("stands", "fails"): "SpECTRE STANDS, ROEMER DOES NOT: the miss is ours", ("stands", "stands"): "BOTH STAND: from this start a moving hole can be cut out in both",
            ("fails", "fails"): "BOTH FAIL: no evidence of a fault that only ours has", ("fails", "stands"): "ROEMER STANDS, SpECTRE DOES NOT: ours needs no repair for this start"}[theirs, ours]


def main(folder, gate=False):
    judged = ("constraint", "metric") if ROEMER_METRIC_ERROR else ("constraint",)       # the last one must fall from grid to grid
    if not ROEMER_METRIC_ERROR:
        print("the metric's error is judged in neither code: Roemer's output has no name here (section 8)")
    speeds, missing, state = (["rest"] if gate else list(SPEEDS)), [], {}
    for code in READ:
        looks = {}
        for s in speeds:
            for g in GRIDS:
                p = path(folder, code, s, g)
                if not os.path.exists(p):
                    missing.append(p)
                    continue
                q = looks[s, g] = look(READ[code](p), SPEEDS[s])
                say = lambda ok: "met" if ok else "MISSED"
                print(f"{code:7} {s:4} {g:6}: {'met    finite to' if q['stable'] else 'MISSED ends at'} {q['last']:.1f}M; mass off by {q['mass']:.1e} ({say(q['mass'] <= MASS)}); "
                      f"place off by {q['place']:.1e}M ({say(q['place'] <= PLACE)}); " + "; ".join(
                          f"{n} {q['early'][n]:.1e} then {q['late'][n]:.1e} ({say(not grows(q, n)) if n in judged else 'reported'})" for n in q["late"]) + f" -> {'stands' if stands(q, judged) else 'does not stand'}")
        if len(looks) < len(speeds) * len(GRIDS):
            continue
        good, started = {}, True
        for s in speeds:
            c, f = looks[s, "coarse"], looks[s, "fine"]
            for n in f["late"]:
                print(f"{code:7} {s:4} coarse over fine, {n}: {c['late'][n] / f['late'][n]:.1f} ({'met' if falls(c, f, n) else 'MISSED'}{'' if n == judged[-1] else ', reported only'})")
            good[s] = speed_stands(looks, s, judged)
            if code == "spectre":
                a, b = c["begin"], f["begin"]
                right = max(a["metric"], b["metric"]) <= START and (b["constraint"] <= a["constraint"] / FALL or max(a["constraint"], b["constraint"]) <= START)   # rounding cannot fall (PLAN.md, the last section)
                started = started and right
                print(f"spectre {s:4} at t = 0: error of the metric {max(a['metric'], b['metric']):.1e}, constraint {a['constraint']:.1e} and {b['constraint']:.1e} ({'met' if right else 'MISSED: the start is not right'})")
            if not stands(c, judged) and stands(f, judged):
                print(f"  reported: {code}, {s}: only the coarse grid does not stand; a third grid would tell")
        state[code] = "gate" if not (good["rest"] and started) else "stands" if all(good.values()) else "fails"
    for p in missing:
        print("not there:", p)
    if missing:
        return 2
    if gate:
        print("GATE:", "; ".join(f"{c} {'does not pass' if q == 'gate' else 'passes'}" for c, q in state.items()))
    else:
        print("ANSWER:", answer(state["spectre"], state["roemer"]))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1], sys.argv[2:] == ["gate"]))
