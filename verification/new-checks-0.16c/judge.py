"""Judge of PLAN.md's checks 5 and 6. Reads the CSV files that run.sh writes; the criteria are those of the plan.
    python3 -I judge.py CHECK FOLDER          (CHECK: 5 or 6)
Ends with 0 if the check passed, 1 if a criterion was missed, 2 if something needed is not there (no verdict)."""
import csv
import math
import os
import sys

import numpy as np


class Missing(Exception):
    pass


def table(path):
    """The columns of a CSV file, and the lines that begin with # (they say that a run ended early)."""
    if not os.path.exists(path):
        raise Missing(f"{path} is not there")
    with open(path) as f:
        lines = [line for line in f if line.strip()]
    stopped = [line.strip() for line in lines if line.startswith("#")]
    rows = list(csv.reader(line for line in lines if not line.startswith("#")))
    if len(rows) < 2:
        raise Missing(f"{path} holds no rows")
    data = np.array(rows[1:], dtype=float)
    return {name: data[:, i] for i, name in enumerate(rows[0])}, stopped


def complete(d, stopped, t_end, columns):
    return not stopped and abs(d["t"][-1] - t_end) < 1e-6 and all(bool(np.all(np.isfinite(d[c]))) for c in columns)


# --- check 5: a spinning hole for a long time -------------------------------------------------------------------
EARLY, LATE = (100, 200), (900, 1000)


def mean(d, column, window):
    return float(np.mean(d[column][(d["t"] >= window[0] - 1e-6) & (d["t"] <= window[1] + 1e-6)]))


def check5(folder):
    out, late = [], {}
    for name in ("low", "medium", "high"):
        d, stopped = table(f"{folder}/check5/{name}.csv")
        full = complete(d, stopped, 1000, ("constraint", "metric_error"))
        out.append((f"5a run {name}: {'runs to 1000M' if full else 'ends at ' + format(d['t'][-1], '.0f') + 'M ' + ' '.join(stopped)}", full))
        if not full:
            out.append((f"5b run {name}: ended early", False))
            continue
        early, late[name] = mean(d, "constraint", EARLY), mean(d, "constraint", LATE)
        growth = late[name] / early - 1
        out.append((f"5b run {name}: constraint {early:.3e} at 100M to 200M, {late[name]:.3e} at 900M to 1000M, change {100 * growth:+.2f} %", growth <= 0.01))
        mass = d["irreducible_mass"][-1]
        out.append((f"5 run {name}: error of the metric {mean(d, 'metric_error', EARLY):.3e} and {mean(d, 'metric_error', LATE):.3e}; irreducible mass at the end {mass:.6f}, exact {HORIZON:.6f}", None))
    if "medium" in late and "high" in late:
        p = math.log(late["medium"] / late["high"]) / math.log(4 / 3)
        out.append((f"5c order of the constraint at 900M to 1000M from run medium to high: {p:.2f}", p >= 3.5))
    else:
        out.append(("5c no order: a run ended early", False))
    return out


# the irreducible mass of a hole of mass 1 and spin^2 = 0.1^2 + 0.2^2 + 0.3^2
HORIZON = math.sqrt(0.5 * (1 + math.sqrt(1 - 0.14)))

# --- check 6: a moving boson star -------------------------------------------------------------------------------
AMPLITUDE, VELOCITY, T_END = 0.05, np.array([0.08, 0.06, 0.0]), 384.0


def check6(folder):
    star, _ = table(f"{folder}/check6/star.csv")
    number = star["number"][0]
    out, lost = [], {}
    for name in ("low", "medium", "high"):
        d, stopped = table(f"{folder}/check6/{name}.csv")
        full = complete(d, stopped, T_END, ("number", "amplitude", "x", "y", "z"))
        judged = name == "high"
        out.append((f"6a run {name}: {'runs to 384' if full else 'ends at ' + format(d['t'][-1], '.0f')}", full))
        if not full:
            continue
        lost[name] = float(np.max(np.abs(d["number"] / number - 1)))
        size = float(np.max(np.abs(d["amplitude"] / AMPLITUDE - 1)))
        half = d["t"] >= T_END / 2 - 1e-6
        v = np.array([np.polyfit(d["t"][half], d[c][half], 1)[0] for c in "xyz"])
        off = float(np.linalg.norm(v - VELOCITY) / np.linalg.norm(VELOCITY))
        place = np.stack([d[c] for c in "xyz"], 1) - np.array([-16.0, -12.0, 0.0]) - d["t"][:, None] * VELOCITY
        out.append((f"6b run {name}: largest error of the boson number {100 * lost[name]:.4f} %", lost[name] <= 1e-3 if judged else None))
        out.append((f"6c run {name}: largest error of the largest |phi| {100 * size:.3f} %", size <= 0.01 if judged else None))
        out.append((f"6d run {name}: velocity ({v[0]:.6f}, {v[1]:.6f}, {v[2]:.6f}), off by {100 * off:.3f} % of the speed", off <= 0.01 if judged else None))
        out.append((f"6 run {name}: largest distance from the exact path {np.max(np.linalg.norm(place, axis=1)):.4f}", None))
    if "medium" in lost and "high" in lost:
        done = max(lost["medium"], lost["high"]) <= 1e-5
        p = math.log(max(lost["medium"], 1e-15) / max(lost["high"], 1e-15)) / math.log(1.25)
        out.append((f"6e the error of the boson number falls at order {p:.2f} from run medium to high" + (", already below 1e-5" if done else ""), done or p >= 3))
    else:
        out.append(("6e no order: a run ended early", False))
    if "high" not in lost:
        out.append(("6b, 6c, 6d: run high ended early", False))
    return out


CHECKS = {"5": check5, "6": check6}


def main(argv):
    if len(argv) != 2 or argv[0] not in CHECKS:
        print(__doc__)
        return 2
    try:
        lines = CHECKS[argv[0]](argv[1])
    except (Missing, KeyError) as e:
        print(f"check {argv[0]}: no verdict: {e}")
        return 2
    lines = [(text, None if ok is None else bool(ok)) for text, ok in lines]      # numpy's False is not Python's False
    for text, ok in lines:
        print(f"{'reported' if ok is None else 'met     ' if ok else 'MISSED  '} {text}")
    passed = all(ok is not False for _, ok in lines)
    print(f"check {argv[0]}: {'passed' if passed else 'failed'}")
    return 0 if passed else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
