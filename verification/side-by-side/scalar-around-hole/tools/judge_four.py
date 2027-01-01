"""Judges the four short runs of ../SCALAR_LISTS.md, section 7, by the criteria fixed there: judge_four.py FOLDER     (numpy not needed)
FOLDER/roemer_a06_{cut,zone,h008,noshift}.csv are the horizon tables as the program writes them; the base is results/spin06/roemer_a06_h010.csv. A missing table is told and not judged."""
import csv, os, sys

HERE = os.path.dirname(os.path.abspath(__file__)); BASE = HERE + "/../results/spin06/roemer_a06_h010.csv"
EXACT, LAMBDA, AREA = 1.71623975, 1e-3, 45.23893421
MATTERS, NOT, SETTLED, AREA_LIMIT = 0.30, 0.10, 0.10, 1.0          # all in %
LOW, SPARE = -0.758, 0.15                                          # Roemer at 0.067M and 100M; run 3 is smooth between the two values with this to spare


def read(path):
    with open(path) as f: rows = [(float(r["t"]), float(r["found"]), float(r["phi"]), float(r["area"])) for r in csv.DictReader(f)]
    near = lambda t: min(rows, key=lambda r: abs(r[0] - t)); off = lambda r: 100 * (r[2] / LAMBDA / EXACT - 1); last = near(100.0)
    late = [r for r in rows if 20 <= r[0] <= 100.01]; why = []
    if last[0] < 97: why.append(f"ends at {last[0]:.1f}M")
    if not late or any(r[1] != 1 for r in late): why.append("the horizon was lost")
    elif max(abs(100 * (r[3] / AREA - 1)) for r in late) > AREA_LIMIT: why.append("the area is off by more than 1 %")
    if not why and not abs(off(last) - off(near(80.0))) <= SETTLED: why.append("not settled between 80M and 100M")
    return off(last), why


def word(change): return "matters" if abs(change) >= MATTERS else "does not matter" if abs(change) <= NOT else "undecided"


def main(folder):
    base, why = read(BASE); print(f"base, 0.1M: {base:+.3f} %" + (f" ({'; '.join(why)})" if why else ""))
    for k in ("cut", "zone", "h008", "noshift"):
        p = f"{folder}/roemer_a06_{k}.csv"
        if not os.path.exists(p): print(f"{k}: no table"); continue
        v, why = read(p); 
        if why: print(f"{k}: does not count ({'; '.join(why)})")
        elif k == "h008": print(f"{k}: {v:+.3f} %: {'smooth' if LOW + SPARE <= v <= base - SPARE else 'a jump'} between {base:+.3f} % at 0.1M and {LOW:+.3f} % at 0.067M")
        else: print(f"{k}: {v:+.3f} %, {v - base:+.3f} % from the base: {word(v - base)}")


if __name__ == "__main__": main(sys.argv[1])
