"""Check H of PLAN.md, by its criteria: python3 judge.py FOLDER [41|61]. Exit: 0 met, 1 missed, 2 something missing.

As read here: "the mean over 100 to 200M" takes every row of the observer with 100 <= t <= 200; "the last 100M" the rows with t >= t_end - 100.
H3: "its value at 20M" is the first row with the horizon found at t >= 20. "The departure is not larger than with the held one" is the size of the change.
"""
import os
import sys

import h5py
import numpy as np

END = {"41": 500.0, "61": 1000.0}


def table(folder, name, series):
    with h5py.File(f"{folder}/{name}.h5", "r") as f:
        return {c: np.array(f[series][c]) for c in f[series]}


def mean(t, v, a, b):
    w = (t >= a - 1e-6) & (t <= b + 1e-6)
    if not w.any() or t[-1] < b - 5:
        raise ValueError(f"no rows from {a} to {b}")
    return v[w].mean()


def numbers(folder, name, end):
    """Everything that is judged or reported of one run."""
    c, h, m = (table(folder, name, s) for s in ("constraints", "horizon", "metric_error"))
    t, v = c["t"], c["gh_constraint"]
    found = h["found"] > 0.5
    start = np.where(found & (h["t"] >= 20 - 1e-6))[0]
    mass = h["irreducible_mass"]
    lost = not len(start) or not found[-1] or h["t"][-1] < end - 25
    return dict(growth=mean(t, v, end - 100, end) / mean(t, v, 100, 200), early=v[t <= 100 + 1e-6].max(),
                mass=np.inf if lost else mass[-1] / mass[start[0]] - 1,
                offset=mean(m["t"], m["metric_error"], end - 100, end), before=mean(m["t"], m["metric_error"], end - 200, end - 100))


def judge(folder, grid):
    end, missed = END[grid], []

    def say(what, good, text):
        print(f"{'met     ' if good else 'MISSED  '} {what} {grid} points: {text}")
        if not good:
            missed.append(what)
    held, new = (numbers(folder, f"{n}_{grid}", end) for n in ("held", "new"))
    speaks = held["growth"] >= 1.3
    print(f"H0 {grid} points: the constraint grows {held['growth']:.3f} times with the held edge (at least 1.3): the test " + ("speaks" if speaks else "says nothing"))
    text = f"the constraint grows {new['growth']:.3f} times with the new edge (at most 1.1)"
    if speaks:
        say("H1", new["growth"] <= 1.1, text)
    else:
        print(f"nothing  H1 {grid} points: {text}")
    say("H2", new["early"] <= 1.2 * held["early"], f"largest to 100M {new['early']:.3e}, held {held['early']:.3e} (at most 1.2 times)")
    say("H3", abs(new["mass"]) <= 0.005 and abs(new["mass"]) <= abs(held["mass"]), f"irreducible mass {100 * new['mass']:+.4f} %, held {100 * held['mass']:+.4f} % (at most 0.5 %, and not more than held)")
    say("H4", new["offset"] <= 1.1 * new["before"], f"error of the metric {new['before']:.3e}, then {new['offset']:.3e} over the last 100M (at most 1.1 times); held {held['before']:.3e}, {held['offset']:.3e}")
    if grid == "41":
        held, new = (numbers(folder, f"{n}_41_double", end)["growth"] for n in ("held", "new"))
        text = f"gamma0 = 2/M: the constraint grows {new:.3f} times with the new edge (at most 1.1), {held:.3f} times with the held one (at least 3)"
        if held >= 3:
            say("H5", new <= 1.1, text)
        else:
            print(f"nothing  H5 41 points: {text}")
    for n in ("new_41_half", "new_41_double") if grid == "41" else ():
        if os.path.exists(f"{folder}/{n}.h5"):
            x = numbers(folder, n, end)
            print(f"reported {n}: constraint {x['growth']:.3f} times, mass {100 * x['mass']:+.4f} %, error of the metric {x['before']:.3e}, {x['offset']:.3e}")
    return missed


def main(a):
    missed, lacking = [], False
    for grid in a[1:] or ("41", "61"):
        try:
            missed += judge(a[0], grid)
        except (OSError, KeyError, ValueError, IndexError) as e:
            print(f"{grid} points: cannot be judged: {e}")
            lacking = True
    return 2 if lacking else int(bool(missed))


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
