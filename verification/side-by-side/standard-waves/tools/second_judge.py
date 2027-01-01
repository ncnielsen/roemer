#!/usr/bin/env python3
"""The verdicts of ../PLAN.md, section 14: second_judge.py FOLDER   (toolkit/ and roemer/ inside). What has not ended is called that and not judged."""
import math, os, statistics, sys

from check_start import first

root = sys.argv[1]
THEIRS = {1: 0.03942, 2: 0.002115}                       # diagonal wave, results/judged.txt
LENGTHS = {"noise_short": (1.0, 10.0, 1.5), "noise": (500.0, 1000.0, 3.0)}
ROUNDING = {1: 1.8e-10, 2: 3.2e-10}                      # the Toolkit's error at T = 1000 with noise in the lapse only, results/judged.txt
METRIC = ("gxx", "gxy", "gxz", "gyy", "gyz", "gzz")


def table(path):
    """{T: first number after it}, and the comment "# mean_K" """
    rows, mean = {}, None
    for l in open(path):
        if l.startswith("# mean_K"):
            mean = float(l.split()[2])
        w = l.split(",")
        try:
            rows[round(float(w[0]), 6)] = float(w[1])
        except (ValueError, IndexError):
            pass
    return rows, mean


def toolkit(name):
    f, e = f"{root}/toolkit/{name}", {}
    for c in METRIC:
        for q in ("minimum", "maximum"):
            for w in map(str.split, open(f"{f}/{c}.{q}.asc")):
                if w and w[0][0] != "#":
                    t, v = round(float(w[1]), 6), abs(float(w[2]) - (c[1] == c[2]))
                    e[t] = math.nan if math.isnan(v) or math.isnan(e.get(t, 0)) else max(e.get(t, 0), v)
    mean = max(abs(next(float(w[2]) for w in map(str.split, open(f"{f}/k{c[1:]}.average.asc")) if w and w[0][0] != "#")) for c in METRIC)
    return e, mean


def done(path):
    return os.path.exists(path + ".done")


# --- the diagonal wave
ratio = {}
for rho in (1, 2):
    f = f"{root}/roemer/diagonal_{rho}"
    if not done(f):
        print(f"diagonal rho {rho}: not ended")
        continue
    e = table(f + ".csv")[0].get(100.0, math.inf)          # a run that stopped early counts as an infinite error
    ratio[rho] = e / THEIRS[rho]
    print(f"diagonal rho {rho}: Roemer in CCZ4 {e:.4g}, Toolkit {THEIRS[rho]:.4g}: {ratio[rho]:.3g} times")
if len(ratio) == 2:
    r = ratio.values()
    print("DIAGONAL:", "the formulation" if all(0.8 <= x <= 1.25 for x in r) else "the programs" if all(x >= 1.5 for x in r) else "not decided")

# --- the noise
for case, (a, b, limit) in LENGTHS.items():
    grown, sized, missing = {"Toolkit": [], "Roemer": []}, {"Toolkit": [], "Roemer": []}, False
    for rho in (1, 2):
        runs = {"Toolkit": [f"{root}/toolkit/{case}_{rho}"], "Roemer": [f"{root}/roemer/{case}_{rho}_{s}" for s in (1, 2, 3)]}
        for who, files in runs.items():
            if who == "Toolkit" and os.path.exists(files[0] + ".refused"):
                print(f"{case} rho {rho} Toolkit: REFUSED, {files[0]}.refused")
            if not all(map(done, files)):
                print(f"{case} rho {rho} {who}: not ended")
                missing = True
                continue
            growth = []
            for s, f in enumerate(files, 1):
                e, mean = toolkit(os.path.basename(f)) if who == "Toolkit" else table(f + ".csv")
                growth.append(math.inf if math.isnan(e[b] / e[a]) else e[b] / e[a])      # so that the median has its meaning
                drift = 2 * b * mean
                size = 5 <= e[b] / e[0.0] <= 10 if case == "noise_short" else abs(e[b] - drift) <= 0.15 * drift + ROUNDING[rho]
                sized[who].append(size)
                print(f"{case} rho {rho} {who} {s}: E(0) {e[0.0]:.3e}, E({b:g}) {e[b]:.3e} = {e[b] / e[0.0]:.3g} E(0); 2 T mean K {drift:.3e}; growth {growth[-1]:.3g} (allowed {limit}); size {'as expected' if size else 'NOT as expected'}")
            grown[who].append(statistics.median(growth) <= limit)
    if missing:
        continue
    t, r = all(grown["Toolkit"]), all(grown["Roemer"])
    word = {(True, True): "alike, both within the limit", (False, False): "alike, both outside the limit", (True, False): "only Roemer outside", (False, True): "only the Toolkit outside"}[t, r]
    off = [w for w in sized if not all(sized[w])]
    print(f"{case.upper()}: growth: {word}; size: {'explained in both' if not off else 'not explained in ' + ' and '.join(off)}")
