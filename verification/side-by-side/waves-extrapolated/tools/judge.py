"""The other tool's waves at infinity by ../PLAN.md, section 8: judge.py FOLDER

FOLDER holds made-up_matched_o2.csv, and for each record (r1: M/32, r1f: M/48) ours_<record>_o1.csv, _o2.csv (`roemer waves --out`), <record>_matched_o1.csv, _o2.csv,
<record>_own_o2.csv. Ends with 0 if there is an answer, 1 if the gate is not passed, 2 if a table is missing."""
import os
import sys

import numpy as np

import common
import record

PUBLISHED = {"E": (0.03506, 0.02 * 0.03506), "J": (0.232, 0.0063)}                        # soft checks, 8a and 8b, unchanged
GATE = 5e-3


def gate(folder):
    u, h = common.read(f"{folder}/made-up_matched_o2.csv")
    exact = {k: v[0] for k, v in record.made_up(u).items()}
    top = max(abs(y).max() for y in exact.values())
    worst = max(abs(h[k] - exact[k]).max() for k in common.MODES) / top
    E, J = np.array(common.energy_and_momentum(u, h)) / common.energy_and_momentum(u, exact) - 1 if common.energy_and_momentum(u, exact)[1] else (np.inf, np.inf)
    ok = max(worst, abs(E), abs(J)) <= GATE
    print(f"gate, made-up wave: strain off by {worst:.1e}, energy {E:+.1e}, angular momentum {J:+.1e}: {'passed' if ok else 'NOT PASSED'}")
    return ok


def main(folder):
    need = ["made-up_matched_o2"] + [f"ours_{r}_o{o}" for r in ("r1", "r1f") for o in (1, 2)] + [f"{r}_{s}" for r in ("r1", "r1f") for s in ("matched_o1", "matched_o2", "own_o2")]
    missing = [n for n in need if not os.path.exists(f"{folder}/{n}.csv")]
    if missing:
        print("not there:", ", ".join(missing))
        return 2
    if not gate(folder):
        return 1
    verdicts = {}
    for r, title in (("r1", "M/32"), ("r1f", "M/48")):
        for o in (1, 2):
            a, b = (dict(zip("EJ", common.energy_and_momentum(*common.read(f"{folder}/{n}.csv")))) for n in (f"ours_{r}_o{o}", f"{r}_matched_o{o}"))
            for q, (value, width) in PUBLISHED.items():
                inside = lambda x: "inside " if abs(x - value) <= width else "OUTSIDE"
                same = abs(a[q] - b[q]) <= width
                verdicts[r, o, q] = same, inside(a[q]) == inside(b[q]), inside(b[q]).strip()
                print(f"{title}, order {o}, {q}: published {value:.5f} +- {width:.5f}; ours {a[q]:.5f} {inside(a[q])}; theirs {b[q]:.5f} {inside(b[q])}; {'alike' if same else 'NOT ALIKE'}")
        E, J = common.energy_and_momentum(*common.read(f"{folder}/{r}_own_o2.csv"))
        print(f"{title}, its own settings, order 2, reported: E {E:.5f}, J {J:.5f}")
    fine = [v for k, v in verdicts.items() if k[0] == "r1f"]
    if all(v[2] == "inside" for v in fine):
        word = "ours alone: from the same spheres the other tool meets the published values"
    elif all(v[0] for v in fine):
        word = "alike: from the same spheres the other tool finds the same values and misses too"
    else:
        word = "both miss, but not alike"
    print("ANSWER (M/48):", word)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
