"""Judges the switches by the criteria R1 to R4 of PLAN.md: python3 -I judge.py DIR. Runs that are not there are left out."""
import csv
import sys
from pathlib import Path

STEPS = ["0.02", "0.01", "0.005"]
SEEN = {"0.02": 1.04e-10, "0.01": 2.05e-10, "0.005": 4.07e-10}


def final_error(path):
    """The error of the news at t = 2.5."""
    rows = list(csv.DictReader(open(path)))
    if abs(float(rows[-1]["u"]) - 2.5) > 1e-9:
        raise SystemExit(f"{path} does not end at 2.5")
    return float(rows[-1]["news_error"])


def say(name, met):
    print(f"{name}: {'met' if met else 'MISSED'}")


def main(folder):
    errors = {}
    for k in range(8):
        for step in STEPS:
            path = folder / f"w{k}_{step}.csv"
            if path.exists():
                errors[f"w{k}", step] = final_error(path)
    print("switch  " + "  ".join(f"{s:>9}" for s in STEPS) + "   0.01/0.02  0.005/0.01")
    for k in range(8):
        e = [errors.get((f"w{k}", s)) for s in STEPS]
        if any(e):
            ratios = [b / a if a and b else None for a, b in zip(e, e[1:])]
            print(f"w{k}      " + "  ".join(f"{v:9.2e}" if v else "        -" for v in e)
                  + "   " + "  ".join(f"{r:9.2f}" if r else "        -" for r in ratios))
    have = lambda w: all((w, s) in errors for s in STEPS)
    if have("w0"):
        say("R1 (w0 as seen before, to 5 %)", all(abs(errors["w0", s] / SEEN[s] - 1) <= 0.05 for s in STEPS))
    for k in range(1, 8):
        if ("w0", "0.005") in errors and (f"w{k}", "0.005") in errors:
            times = errors["w0", "0.005"] / errors[f"w{k}", "0.005"]
            print(f"w{k}: at 0.005 {times:.1f} times smaller than w0")
    for w in ("w5", "w7"):
        if have(w) and have("w0"):
            e = [errors[w, s] for s in STEPS]
            say(f"R2 for {w} (half the step: at most 1.2 times)", all(b <= 1.2 * a for a, b in zip(e, e[1:])))
            say(f"R3 for {w} (at 0.005 at most a tenth of w0)", e[2] <= 0.1 * errors["w0", "0.005"])
    for path in sorted(folder.glob("round_trip_l*.csv")):
        rows = {(r["spin"], r["times"]): r for r in csv.DictReader(open(path))}
        grown = {s: [float(rows[s, "1000"][form]) / float(rows[s, "125"][form]) for form in ("replaced", "removed")] for s in "02"}
        print(f"{path.stem}: 1000 over 125 times, spin 0 and 2: replaced {grown['0'][0]:.2f} and {grown['2'][0]:.2f}, "
              f"removed {grown['0'][1]:.2f} and {grown['2'][1]:.2f}")
        say(f"R4 on {path.stem} (removed: at most 2 times)", all(g[1] <= 2.0 for g in grown.values()))


main(Path(sys.argv[1]))
