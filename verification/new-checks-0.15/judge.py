#!/usr/bin/env python3
"""Judges the runs of run.sh by the marks of PLAN.md, written before the runs.   python3 judge.py FOLDER

One line per mark: PASS, MISSED or NOT RUN. A check passes only if all its deciding marks pass; "reported" lines decide nothing.
A run that is missing or has not ended is NOT RUN, and its check is then not judged. The exit code is 0 only if every check has been judged."""
import math, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from make_jobs import PAPER, WAVES  # noqa: E402

R = (1, 2, 4)
NAN = float("nan")
TALLY = {}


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
        return max(v) if v and self.crash is None else NAN

    def last(self):
        return self.rows[-1]["T"] if self.rows else NAN


def order(a, b):
    return math.log2(a / b) if a > 0 and b > 0 else NAN


class Check:
    def __init__(self, title):
        self.verdicts = []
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
        self.line(mark, what, v, limit, verdict if decides else f"({verdict.lower()}; reported, decides nothing)")
        return verdict

    def below(self, mark, what, runs, value, limit, decides=True):
        return self.mark(mark, what, runs, value, lambda v: v <= limit, f"<= {limit:.4g}", decides)

    def band(self, mark, what, runs, value, a=3.5, b=4.5, decides=True):
        return self.mark(mark, what, runs, value, lambda v: a <= v <= b, f"{a:g} to {b:g}", decides)

    def reaches(self, mark, what, run, t, decides=True):
        return self.mark(mark, what, [run], lambda: run.last() if run.crash is None else f"ends {run.crash:g}", lambda v: v == t, f"finite to {t:g}", decides)

    def end(self, passed):
        v = self.verdicts
        result = "NOT JUDGED (runs missing)" if "NOT RUN" in v else passed if "MISSED" not in v else f"FAILED ({v.count('MISSED')} of {len(v)} marks missed)"
        print(f"  -> {result}")
        TALLY[len(TALLY) + 1] = (v.count("PASS"), v.count("MISSED"), v.count("NOT RUN"), result)
        return result


# Daverio, Dirian & Mitsou 2018, read from the figures in ../ten-checks/plan_marks.md (commit c13613f1)
NOISE = {0: {1: 9.88e-10, 2: 2.58e-10, 4: 6.64e-11}, 1: {1: 1.10e-9, 2: 2.89e-10, 4: 7.33e-11}}
COLLAPSING = {"ccz4": {"late": {1: 4.97e-3, 2: 3.40e-4, 4: 2.19e-5}, "whole": {1: 0.115, 2: 7.66e-3, 4: 4.91e-4}},
              "z4c": {"late": {1: 3.15e-3, 2: 1.96e-4, 4: 1.25e-5}, "whole": {1: 0.111, 2: 6.23e-3, 4: 3.64e-4}}}
EXPANDING = {"ccz4": {(5, 2): 6.32e-3, (5, 4): 3.88e-4, (10, 2): 2.96, (10, 4): 0.231}, "z4c": {(5, 2): 9.22e-3, (5, 4): 5.67e-4, (10, 2): 8.95, (10, 4): 0.628}}
ENDS = {"ccz4": {1: 36, 2: 23, 4: 25}, "z4c": {1: 18, 2: 23, 4: 24}}  # 90 % of the paper's, in t


def noise_marks(c, load, tag, decides=True):
    for f in ("z4c", "ccz4"):
        for k in (0, 1):
            x = {r: load(f"robust-stability_{r}_{f}_0_{k}_0.1_10_specified_0.02") for r in R}
            e = {r: x[r].median(9.5, 10, "linf_g") for r in R}
            for r in R:
                n = f"{tag} {f} kappa {k} rho {r}"
                if f == "ccz4":
                    c.below("1a", f"{n}: error of g_xx at T = 9.5 to 10", [x[r]], lambda: e[r], 2 * NOISE[k][r], decides)
                c.below("1c", f"{n}: E(10)/E(1)", [x[r]], lambda: e[r] / x[r].median(1, 1.5, "linf_g"), 2.6 if k else 1.5, decides)
            for a, b in ((1, 2), (2, 4)):
                c.band("1b", f"{tag} {f} kappa {k}: E(rho {a})/E(rho {b}) at T = 10", [x[a], x[b]], lambda: e[a] / e[b], 2.5, 7, decides)
        for r in R:
            y = load(f"robust-stability_{r}_{f}_0_0_0.5_1000_specified")
            c.reaches("1d", f"{tag} {f} undamped rho {r}", y, 1000, decides)
            c.below("1d", f"{tag} {f} undamped rho {r}: E(1000)/E(500)", [y], lambda: y.at(1000, "linf_g") / y.at(500, "linf_g"), 3, decides)
    for r in R:
        y = load(f"robust-stability_{r}_z4c_0.02_0.02_0.5_1000_puncture-ch")
        c.reaches("1d", f"{tag} z4c puncture gauge rho {r}", y, 1000, decides)
        c.below("1d", f"{tag} z4c puncture gauge rho {r}: H(1000)/H(10)", [y], lambda: y.at(1000, "H_l2") / y.at(10, "H_l2"), 1, decides)


def noise(root):
    c = Check("1  Robust stability, noise on flat space, with the option impose_algebraic_constraints")
    for s in (0, 1, 2):
        noise_marks(c, lambda n: Run(os.path.join(root, f"noise_{s}"), n), f"sample {s}")
    c.end("PASSED WITH THIS OPTION (impose_algebraic_constraints; off by default)")
    c = Check("1' The same without the option, sample 0: the old check with this code, reported")
    noise_marks(c, lambda n: Run(os.path.join(root, "noise_default"), n), "default", decides=False)


def system(f):
    """name, formulation of the paper's table, suffixes of the files (collapsing, expanding)"""
    if f != "d18":
        return [(f"solver's {f}", f, "", "_kscale=option")]
    paper = PAPER.replace(" ", "_")
    return [(f"paper's Z4c, Theta damped at {rate} kappa alpha", "z4c", f"_ktheta={rate}_{paper}", f"_kscale=none_ktheta={rate}_{paper}") for rate in (2, 1)]


def collapsing(root):
    c = Check("2  Gowdy, collapsing: the paper's own system against the paper, the solver's Z4c by its order, CCZ4 as before")
    for f in ("d18", "ccz4", "z4c"):
        for name, table, suffix, _ in system(f):
            x = {r: Run(os.path.join(root, "collapsing"), f"gowdy-collapsing_{r}_{f}_0.05_1_0.25_1000_specified{suffix}") for r in R}
            for r in R:
                c.reaches("2a", f"{name} rho {r}", x[r], 1000)
            for part, after in (("late", 909.8), ("whole", -1.0)):
                e = {r: x[r].largest("linf_g", after) for r in R}
                for r in R:
                    # the old mark 8b; for the solver's Z4c it compares two systems of equations: applied, printed, not deciding
                    c.below("2b" if f != "z4c" else "8b", f"{name} rho {r}: error of g_xx / paper's, {part} maximum", [x[r]], lambda: e[r] / COLLAPSING[table][part][r], 2, decides=f != "z4c")
                if part == "late":
                    c.band("2c", f"{name}: order of the late maximum, rho 2 to 4", [x[2], x[4]], lambda: order(e[2], e[4]))
    c.end("PASSED, as a replacement check: the old mark 8b for the solver's Z4c stands beside it as printed above")


def expanding(root):
    c = Check("3  Gowdy, expanding, with the option divide_by_lapse, old marks")
    for f in ("z4c", "ccz4", "d18"):
        for name, table, _, suffix in system(f):
            x = {r: Run(os.path.join(root, "expanding"), f"gowdy-expanding_{r}_{f}_0.05_1_0.25_45_algebraic{suffix}") for r in R}
            for (t, r), v in EXPANDING[table].items():
                c.below("3a", f"{name} rho {r}: error of g_xx at t = {t} / paper's", [x[r]], lambda: x[r].at(t - 1, "linf_g") / v, 2)
            c.band("3b", f"{name}: order at t = 5, rho 2 to 4", [x[2], x[4]], lambda: order(x[2].at(4, "linf_g"), x[4].at(4, "linf_g")))
            for r in R:
                # t = T + 1; the first output with a relative error above 1, or the last finite one
                end = lambda: next((q["T"] for q in x[r].rows if not q["rel_g"] <= 1), x[r].last()) + 1
                c.mark("3c", f"{name} rho {r}: ends at t", [x[r]], end, lambda v: v >= ENDS[table][r], f">= {ENDS[table][r]}")
    c.end("PASSED WITH THIS OPTION (divide_by_lapse; off by default)")


def reference(root, a, n, kind, t):
    """rows of the independent solution; None if it is missing or ends early"""
    path = os.path.join(root, "waves", f"ref_{a}_{n}_{t}_2_{kind}.csv")
    if not os.path.exists(path):
        return None
    return [[float(v) for v in q.split()] for q in open(path) if q[0] != "#"]


def waves(root):
    for kind in ("plain", "shifted"):
        c = Check(f"4  Gauge wave in the puncture gauge against the independent solution, {kind} wave")
        by_amplitude = {}
        for a, (t, *points) in WAVES.items():
            before, wave = len(c.verdicts), float(a) / 2
            p, q = (reference(root, a, n, kind, t) for n in points)
            x = {r: Run(os.path.join(root, "waves"), f"{'shifted-' if kind == 'shifted' else ''}gauge-wave-{a}_{r}_z4c_0.02_0_0.25_{t}_puncture-ch_every=2") for r in R}
            here = p is not None and q is not None
            full = here and len(p) == len(q) == t // 2 + 1
            gap = lambda: max(abs(u[i] - v[i]) for u, v in zip(p, q) for i in range(1, 7)) / wave if full else NAN
            there = [type("Reference", (), {"ok": here})]
            c.below("4a", f"A = {a}: reference, N against 2N points, of the wave", there, gap, 1e-3)
            c.below("4a", f"A = {a}: reference, change of its conserved integral", there, lambda: max(abs(v[7] / q[0][7] - 1) for v in q) if full else NAN, 1e-6)
            d = {}
            for k, r in enumerate(R):
                rows = x[r].rows
                same = full and len(rows) == len(q) and all(abs(u["T"] - v[0]) < 1e-6 for u, v in zip(rows, q))
                d[r] = max(max(abs(u["alpha_min"] - v[1 + 2 * k]), abs(u["alpha_max"] - v[2 + 2 * k])) for u, v in zip(rows, q)) / wave if same else NAN
            c.below("4b", f"A = {a}: difference of the lapse at rho 4 to T = {t}, of the wave", there + [x[4]], lambda: d[4], 0.02)
            c.band("4c", f"A = {a}: order of that difference, rho 2 to 4", there + [x[2], x[4]], lambda: order(d[2], d[4]))
            c.below("4b", f"A = {a}: the same at rho 1", there + [x[1]], lambda: d[1], 0.02, decides=False)
            v = c.verdicts[before:]
            by_amplitude[a] = "not judged" if "NOT RUN" in v else "failed" if "MISSED" in v else "passed"
        c.end("PASSED at all three amplitudes")
        # the replacement check of the plan is A = 0.07; the two neighbours are new and say how far its verdict may be generalised
        print(f"     by amplitude: " + ", ".join(f"{a}: {v}" for a, v in by_amplitude.items()) + "." +
              (" To be written as: passed at A = 0.07 only, failed beside it." if by_amplitude["0.07"] == "passed" and "failed" in by_amplitude.values() else ""))


if __name__ == "__main__":
    if len(sys.argv) != 2 or not os.path.isdir(sys.argv[1]):
        sys.exit(__doc__)
    folder = sys.argv[1]
    for f in ("commit", "started", "ended"):
        path = os.path.join(folder, f)
        print(f"{f}: {open(path).read().strip() if os.path.exists(path) else 'not recorded'}")
    for check in (noise, collapsing, expanding, waves):
        check(folder)
    print("\nThe old checks stay failed beside these. PLAN.md says what each new verdict may be called.")
    sys.exit(1 if any(t[2] for t in TALLY.values()) else 0)
