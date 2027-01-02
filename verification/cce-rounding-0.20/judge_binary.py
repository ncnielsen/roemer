"""Judges R8 of PLAN.md: python3 -I judge_binary.py DIR. Ends with 1 if a criterion is missed or a run is not there."""
import csv
import math
import sys
from pathlib import Path


def last_row(path):
    """The values at u = 200, and whether everything in the file is finite and it reaches that time."""
    if not path.exists():
        raise SystemExit(f"{path} is not there: no verdict")
    lines = [line for line in open(path) if line.strip()]
    rows = [[float(v) for v in row] for row in csv.reader(line for line in lines[1:] if not line.startswith("#"))]
    whole = not any(line.startswith("#") for line in lines) and abs(rows[-1][0] - 200) < 1e-6
    return rows[-1], whole and all(math.isfinite(v) for row in rows for v in row)


def main(folder):
    all_met = True
    for l_max in (16, 20, 24):
        today, today_finite = last_row(folder / f"binary_l{l_max}_replace.csv")
        repair, finite = last_row(folder / f"binary_l{l_max}_remove.csv")
        largest = max(abs(v) for v in today[3:])
        time = max(abs(a - b) for a, b in zip(today[3:], repair[3:])) / largest
        h = complex(today[1], today[2])
        strain = abs(complex(repair[1], repair[2]) - h) / abs(h)
        met = today_finite and finite and time <= 0.01 and strain <= 0.01
        all_met = all_met and met
        print(f"R8 l_max {l_max}: {'met' if met else 'MISSED'}: finite today {today_finite}, repair {finite}; largest |inertial time - u| {largest:.4f}, "
              f"|h22| {abs(h):.4e}; they differ by {time:.2e} and {strain:.2e} of these (allowed 0.01)")
    return 0 if all_met else 1


sys.exit(main(Path(sys.argv[1])))
