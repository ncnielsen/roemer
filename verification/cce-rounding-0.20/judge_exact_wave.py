"""Judges R5 of PLAN.md: python3 -I judge_exact_wave.py DIR. Ends with 1 if a criterion is missed."""
import csv
import subprocess
import sys
from pathlib import Path

OLD = Path(__file__).resolve().parent.parent / "new-checks-0.16b" / "judge.py"


def largest_error(path):
    return max(float(r["news_error"]) for r in csv.DictReader(open(path)))


def main(folder):
    passed = {}
    for form in ("today", "repair"):
        print(f"check 10 of new-checks-0.16b, {form}:", flush=True)
        passed[form] = subprocess.run([sys.executable, "-I", OLD, "10", folder / form]).returncode == 0
    no_worse = True
    for a in ("0.01", "0.1"):
        for l_max in (8, 10, 12, 14, 16):
            today, repair = (largest_error(folder / form / "check10" / f"a{a}_l{l_max}.csv") for form in ("today", "repair"))
            no_worse = no_worse and repair <= 1.05 * today
            print(f"A = {a}, l_max = {l_max}: largest error of the news {today:.3e} today, {repair:.3e} with the repair, {repair / today:.3f} times")
    print(f"R5, the old criteria with the repair: {'met' if passed['repair'] else 'MISSED'}")
    print(f"R5, no error above 1.05 times today's: {'met' if no_worse else 'MISSED'}")
    return 0 if passed["repair"] and no_worse else 1


sys.exit(main(Path(sys.argv[1])))
