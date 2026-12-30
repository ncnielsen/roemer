"""Judge of ../PLAN.md: judge.py FOLDER     FOLDER: mini.csv, s170_1.csv, s170_2.csv, s170_wide.csv from driver.cpp
Ends with 0 if a word was found, 1 if the solver is not fit for use, 2 if something is missing."""
import csv, os, sys

ROEMER = 0.713056
PRINTED = {"0.7134 (arXiv:2212.08023)": (0.7134, 1e-4), "0.713 (arXiv:2108.11995)": (0.713, 1e-3)}      # value, one unit of the last digit
MINI = (0.395, 0.971, 1e-3)                                                                             # a published mini star: mass, frequency, one unit


def table(path):
    with open(path) as f: r = list(csv.DictReader(f))
    if not r: raise FileNotFoundError(path + " is empty")
    return {k: float(v) for k, v in r[0].items()}


def word(m, change):
    """m: mass at the finer setting; change: the largest change of the mass between the settings"""
    out = {}
    for name, (value, unit) in PRINTED.items():
        off = abs(m - value) / unit; out[name] = "agrees" if off <= 0.5 else "undecided" if off <= 1.5 else "differs"
    out["Roemer"] = "agrees" if abs(m - ROEMER) <= 1e-5 else "differs"
    if change > abs(0.7134 - ROEMER) / 4: return out, "not decided: the solver's own error is too large"
    if out["Roemer"] == "agrees" and out["0.7134 (arXiv:2212.08023)"] != "agrees": return out, "with Roemer, not with the printed 0.7134"
    if out["0.7134 (arXiv:2212.08023)"] == "agrees": return out, "with the printed 0.7134, not with Roemer"
    return out, "not decided: with neither"


def main(folder):
    try: mini, a, b, wide = (table(os.path.join(folder, n + ".csv")) for n in ("mini", "s170_1", "s170_2", "s170_wide"))
    except FileNotFoundError as e: print("no verdict:", e); return 2
    fit = abs(mini["mass"] - MINI[0]) <= 0.5 * MINI[2] and abs(mini["frequency"] - MINI[1]) <= 0.5 * MINI[2]
    print(f"mini star: mass {mini['mass']:.5f}, frequency {mini['frequency']:.5f}: {'fit for use' if fit else 'NOT fit for use'}")
    if not fit: return 1
    change = max(abs(b["mass"] - a["mass"]), abs(b["mass"] - wide["mass"])); out, w = word(b["mass"], change)
    print(f"S-170: mass {b['mass']:.7f} (at infinity by its other formula {b['adm_mass']:.7f}), frequency {b['frequency']:.6f}, largest change between settings {change:.1e}")
    for n, s in out.items(): print(f"  {n}: {s}")
    print("word:", w); return 0


if __name__ == "__main__": sys.exit(main(sys.argv[1]) if len(sys.argv) == 2 else (print(__doc__) or 2))
