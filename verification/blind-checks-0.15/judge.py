#!/usr/bin/env python3
"""Judges the runs of run.sh by the marks of PLAN.md, written before the runs.   python3 judge.py FOLDER

One line per mark: PASS, MISSED, UNDECIDED (stars only) or NOT RUN. A check passes only if all its deciding marks pass; lines in brackets decide nothing.
A run that is missing or has not ended is NOT RUN, and its check is then not judged. The exit code is 0 only if every check has been judged."""
import math, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from make_jobs import RHOS, STARS, WAVES  # noqa: E402

NAN = float("nan")
TALLY = {}


def top(values):
    """The largest value; NaN if any is NaN, which max() alone would pass over."""
    v = list(values)
    return NAN if any(math.isnan(x) for x in v) else max(v)


class Run:
    """The rows of one CSV file by column name; `ok` if the program ended by itself; `crash`: time of the first output that is not finite."""

    def __init__(self, folder, name):
        self.name, self.crash, self.ok, self.rows = name, None, False, []
        path = os.path.join(folder, name + ".csv")
        if not os.path.exists(path):
            return
        with open(path) as f:
            for line in f:
                if line.startswith("T,"):
                    self.columns = line.strip().split(",")
                elif line.startswith("# crash"):
                    self.crash = float(line.split("=")[1])
                elif line[:1].isdigit():
                    self.rows.append(dict(zip(self.columns, map(float, line.split(",")))))
        self.ok = bool(self.rows)

    def at(self, t, c):
        return next((x[c] for x in self.rows if abs(x["T"] - t) < 1e-6), NAN)

    def median(self, a, b, c):
        v = sorted(x[c] for x in self.rows if a - 1e-9 <= x["T"] <= b + 1e-9)
        return v[len(v) // 2] if v else NAN

    def largest(self, c, after=-1.0):
        """NaN if the run stopped early: a run that is lost has no maximum over its whole length."""
        v = [x[c] for x in self.rows if x["T"] > after]
        return top(v) if v and self.crash is None else NAN

    def last(self):
        return self.rows[-1]["T"] if self.rows else NAN


def order(a, b, ratio=2):
    return math.log(a / b) / math.log(ratio) if a > 0 and b > 0 else NAN


class Check:
    def __init__(self, title):
        self.verdicts, self.aside = [], "reported, not counted"
        print(f"\n== {title}")

    def line(self, mark, what, value, limit, verdict):
        value = f"{value:.4g}" if isinstance(value, float) else str(value)
        print(f"{mark:4s} {what:84s} {value:>12s}  {limit:24s} {verdict}")

    def mark(self, mark, what, runs, value, good, limit, decides=True):
        """value() and good(value) are asked only if every run is there; a comparison with NaN is false, so it misses."""
        if not all(r.ok for r in runs):
            verdict, v = "NOT RUN", "-"
        else:
            v = value()
            verdict = "PASS" if good(v) else "MISSED"
        if decides:
            self.verdicts.append(verdict)
        self.line(mark, what, v, limit, verdict if decides else f"({verdict.lower()}; {self.aside})")
        return verdict

    def below(self, mark, what, runs, value, limit, decides=True):
        return self.mark(mark, what, runs, value, lambda v: v <= limit, f"<= {limit:.4g}", decides)

    def band(self, mark, what, runs, value, a=3.5, b=4.5, decides=True):
        return self.mark(mark, what, runs, value, lambda v: a <= v <= b, f"{a:g} to {b:g}", decides)

    def reaches(self, mark, what, run, t, decides=True):
        return self.mark(mark, what, [run], lambda: run.last() if run.crash is None else f"ends {run.crash:g}", lambda v: isinstance(v, float) and abs(v - t) < 1e-6, f"finite to {t:g}", decides)

    def end(self, passed):
        v = self.verdicts
        result = "NOT JUDGED (runs missing)" if "NOT RUN" in v else f"FAILED ({v.count('MISSED')} of {len(v)} marks missed)" if "MISSED" in v else "UNDECIDED, so not passed" if "UNDECIDED" in v else passed
        print(f"  -> {result}")
        TALLY[len(TALLY) + 1] = (v.count("PASS"), v.count("MISSED"), v.count("NOT RUN"), result)
        return result


# largest error of g_xx of the solver at rho = 2 and 4, seen on 23 and 24 December (../new-checks-0.15/results/judge.txt)
SEEN = {"z4c": {"late": (4.717e-4, 2.995e-5), "whole": (1.474e-2, 9.360e-4)}, "ccz4": {"late": (4.61e-4, 2.93e-5), "whole": (9.90e-3, 6.28e-4)}}
# Daverio, Dirian & Mitsou 2018, CCZ4-d at rho = 2 and 4 (../ten-checks/plan_marks.md, commit c13613f1)
PAPER = {"late": (3.40e-4, 2.19e-5), "whole": (7.66e-3, 4.91e-4)}


def size_limit(seen, r):
    """The seen error at the next coarser of rho = 2, 4, carried on at the lowest order that the band allows, 3.5."""
    return seen[0] * (2 / r) ** 3.5 if r < 4 else seen[1] * (4 / r) ** 3.5


def between(two, r):
    """The value at rho = r between those at 2 and 4, a straight line in the logarithms."""
    return two[0] * (r / 2) ** -order(*two)


def collapsing(root, rhos=RHOS):
    for f in ("z4c", "ccz4"):
        c = Check(f"A  Gowdy, collapsing, against the exact solution: {f}")
        x = {r: Run(os.path.join(root, "collapsing"), f"gowdy-collapsing_{r}_{f}_0.05_1_0.25_1000_specified") for r in rhos}
        for r in rhos:
            c.reaches("A1", f"rho {r}", x[r], 1000)
        for part, after in (("late", 909.8), ("whole", -1.0)):
            e = {r: x[r].largest("linf_g", after) for r in rhos}
            for a, b in zip(rhos, rhos[1:]):
                c.band("A2", f"order of the {part} maximum, rho {a} to {b}", [x[a], x[b]], lambda: order(e[a], e[b], b / a))
            for r in rhos:
                c.below("A3", f"rho {r}: error of g_xx, {part} maximum", [x[r]], lambda: e[r], size_limit(SEEN[f][part], r))
                if f == "ccz4" and 2 <= r <= 4:
                    c.below("A4", f"rho {r}: the same / the paper's between rho 2 and 4", [x[r]], lambda: e[r] / between(PAPER[part], r), 2)
        c.end("PASSED, from rho 3 on")


def reference(root, a, n, kind, t):
    """rows of the independent solution; None if it is missing or ends early"""
    path = os.path.join(root, "waves", f"ref_{a}_{n}_{t}_2_{kind}.csv")
    if not os.path.exists(path):
        return None
    return [[float(v) for v in q.split()] for q in open(path) if q[0] != "#"]


def waves(root, amplitudes=WAVES, pair=(4, 8)):
    for kind in ("plain", "shifted"):
        c = Check(f"B  Gauge wave in the puncture gauge against the independent solution, {kind} wave")
        for a, (t, *points) in amplitudes.items():
            wave = float(a) / 2
            p, q = (reference(root, a, n, kind, t) for n in points)
            x = {r: Run(os.path.join(root, "waves"), f"{'shifted-' if kind == 'shifted' else ''}gauge-wave-{a}_{r}_z4c_0.02_0_0.25_{t}_puncture-ch_every=2") for r in pair}
            here = p is not None and q is not None
            full = here and len(p) == len(q) == t // 2 + 1
            gap = lambda: top(abs(u[i] - v[i]) for u, v in zip(p, q) for i in range(1, 7)) / wave if full else NAN
            there = [type("Reference", (), {"ok": here})]
            c.below("B1", f"A = {a}: reference, N against 2N points, of the wave", there, gap, 1e-3)
            c.below("B1", f"A = {a}: reference, change of its conserved integral", there, lambda: top(abs(v[7] / q[0][7] - 1) for v in q) if full else NAN, 1e-6)
            d = {}
            for r in pair:
                k = {1: 0, 2: 1, 4: 2, 8: 2}[r]  # the reference gives its extremes on 50, 100 and 200 points; rho = 8 has 400
                rows = x[r].rows
                same = full and len(rows) == len(q) and all(abs(u["T"] - v[0]) < 1e-6 for u, v in zip(rows, q))
                d[r] = top(abs(u[c] - v[i + 2 * k]) for u, v in zip(rows, q) for c, i in (("alpha_min", 1), ("alpha_max", 2))) / wave if same else NAN
            lo, hi = pair
            c.below("B2", f"A = {a}: difference of the lapse at rho {hi} to T = {t}, of the wave", there + [x[hi]], lambda: d[hi], 0.02)
            c.band("B3", f"A = {a}: order of that difference, rho {lo} to {hi}", there + [x[lo], x[hi]], lambda: order(d[lo], d[hi]))
            c.below("B2", f"A = {a}: the same difference at rho {lo}", there + [x[lo]], lambda: d[lo], 0.02, decides=False)
        c.end(f"PASSED, from rho {pair[1]} on")


TITLES = {"macedo": "C1 Boson stars, mini and massive (1307.4812)", "solitonic": "C2 Boson stars, solitonic, sigma0 = 0.05 (1307.4812)",
          "compact-boson": "C3 Boson stars, ultra-compact (1709.06118)", "compact-proca": "C4 Proca stars, ultra-compact (1709.06118)", "sanchis": "C5 Proca stars PS00 and PS0 (1806.07779)"}

# what solver/examples/blind_stars.rs prints for a star that it found; for one that it did not find it prints the one line "none"
QUANTITIES = {"macedo": ["centre", "omega", "M", "R99"], "solitonic": ["centre", "omega", "M", "R99"], "compact-boson": ["omega", "M", "Q"], "compact-proca": ["omega", "M", "Q"],
              "sanchis": ["centre", "omega", "M", "Q"]}


def stars(root, groups=STARS):
    for g, names in groups.items():
        c = Check(TITLES[g])
        for s in names:
            path = os.path.join(root, "stars", s + ".csv")
            rows = [q.strip().split(",") for q in open(path)] if os.path.exists(path) else []
            rows = [w for w in rows if w[0] == s]
            whole = [q for q in QUANTITIES[g] if (s, q) != ("mini-II", "R99")]  # PLAN.md: the paper contradicts itself there
            if [w[1] for w in rows] not in (whole, ["none"]):
                c.verdicts.append("NOT RUN")
                c.line("C", s, "-", "<= 0.5 units", "NOT RUN")
                continue
            for w in rows:
                u, h = float(w[4]), float(w[5])
                verdict = "PASS" if abs(u) <= 0.5 else "UNDECIDED" if abs(u) <= 1.5 else "MISSED"
                if not abs(u - h) <= 0.25:
                    verdict = "MISSED"
                c.verdicts.append(verdict)
                c.line("C", f"{s} {w[1]}: printed {w[2]}, ours {w[3]}; half the step moves it by {abs(u - h):.2g} units", u, "<= 0.5 units", verdict)
        c.end("PASSED")


if __name__ == "__main__":
    if len(sys.argv) != 2 or not os.path.isdir(sys.argv[1]):
        sys.exit(__doc__)
    folder = sys.argv[1]
    for f in ("commit", "started", "ended"):
        path = os.path.join(folder, f)
        print(f"{f}: {open(path).read().strip() if os.path.exists(path) else 'not recorded'}")
    for check in (collapsing, waves, stars):
        check(folder)
    print("\nThe old checks stay failed beside these. PLAN.md says what each new verdict may be called.")
    sys.exit(1 if any(t[2] for t in TALLY.values()) else 0)
