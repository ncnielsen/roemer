#!/usr/bin/env python3
"""Judges the stars of run.sh by the criteria of PLAN.md.   python3 judge.py FOLDER [REFERENCE]

PASS, MISSED, UNDECIDED or NOT RUN for each number; the check passes only if all eight pass. The exit code is 0 if the check was judged."""
import csv, math, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
QUANTITIES = ("M", "N", "r99", "C")
STEPS = ("0.001", "0.0005")
STEP_LIMIT = 0.1  # change from one step to the other, in units of the last printed digit


def unit(printed):
    """Value of one unit of the last printed digit."""
    return 10.0 ** -len(printed.partition(".")[2])


def read(path):
    with open(path) as f:
        return list(csv.DictReader(f))


def chosen(rows):
    """The one star with at least two light rings; else a word for what is wrong."""
    try:
        if not rows or not all(math.isfinite(float(r[q])) and float(r[q]) > 0 for r in rows for q in QUANTITIES):
            return "NOT RUN"
        ultra = [r for r in rows if int(r["light_rings"]) >= 2]
    except (KeyError, TypeError, ValueError):
        return "NOT RUN"
    return ultra[0] if len(ultra) == 1 else "MISSED" if not ultra else "UNDECIDED"


def number(printed, coarse, fine):
    """Verdict on one number, its distance and its step change in units of the last digit."""
    u = unit(printed)
    off, change = abs(fine - float(printed)) / u, abs(coarse - fine) / u
    if not change <= STEP_LIMIT:
        return "UNDECIDED", off, change
    return ("PASS" if off <= 0.5 + change + 1e-9 else "MISSED"), off, change


def judge(folder, reference):
    verdicts = []
    table = read(os.path.join(reference, "table.csv"))
    if len(table) != 2:
        raise SystemExit("the reference must have two stars")
    for star in table:
        print(f"\n== {star['model']}")
        files = [os.path.join(folder, f"{star['model']}_{dr}.csv") for dr in STEPS]
        # the program ran and found no star: that is a miss, not a gap
        refused = [os.path.exists(f + ".err") and os.path.getsize(f + ".err") > 0 and not os.path.exists(f) for f in files]
        if any(refused):
            picks = ["MISSED"]
        elif not all(map(os.path.exists, files)):
            picks = ["NOT RUN"]
        else:
            picks = [chosen(read(f)) for f in files]
        words = [p for p in picks if isinstance(p, str)]
        if words:
            word = next(w for w in ("NOT RUN", "MISSED", "UNDECIDED") if w in words)
            print(f"  no star to compare: {word}")
            verdicts += [word] * len(QUANTITIES)
            continue
        for q in QUANTITIES:
            v, off, change = number(star[q], float(picks[0][q]), float(picks[1][q]))
            print(f"  {q:4s} printed {star[q]:>8s}  ours {float(picks[1][q]):14.8f}  {off:8.3f} units (limit {0.5 + change:.3f}); step {change:.1e} units (limit {STEP_LIMIT})  {v}")
            verdicts.append(v)
    result = "NOT JUDGED" if "NOT RUN" in verdicts else "FAILED" if "MISSED" in verdicts else "UNDECIDED, so not passed" if "UNDECIDED" in verdicts else "PASSED"
    print(f"\n{verdicts.count('PASS')} of {len(verdicts)} numbers agree -> {result}")
    return result


if __name__ == "__main__":
    folder = sys.argv[1]
    if not os.path.exists(os.path.join(folder, "ended")):
        raise SystemExit("the run has not ended: nothing is judged")
    sys.exit(judge(folder, sys.argv[2] if len(sys.argv) > 2 else os.path.join(HERE, "reference")) == "NOT JUDGED")
