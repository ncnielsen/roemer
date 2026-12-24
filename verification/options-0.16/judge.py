#!/usr/bin/env python3
"""Judge an option against the default by section 2 of context_ai_assisted_development/08_documentation/plan_options.md.
Written and committed before any run of its section 3.

    judge.py check  DEFAULT.h5 OPTION.h5 --key KEY              only: may the two be compared?
    judge.py r1     DEFAULT.h5 OPTION.h5 --key KEY [--roemer PATH --sxs SXS1132_H22.txt]
    judge.py run    DEFAULT.h5 OPTION.h5 --key KEY [--from T] [--to T] [--rest] [--merger-ms D O]
    judge.py values FILE.json                                   errors, orders and times that other judges have measured

KEY: impose_algebraic_constraints, divide_by_lapse, ricci_gamma, dissipation_weight, a_outer; several times for the run of the accepted ones
together. A pair is refused (exit 2) unless both were made by one known program and their run files differ in exactly these keys.
--rest: the hole should stay where it is. --final: this pair is the repetition at a finer spacing after a ratio of 2 at one output.
--same-card: the two ran alone on equal cards, so their times may be compared. Whether 1.25 (runs with a fluid) or 1.5 holds is read from the run file.
Needs Python 3.11, numpy and, for .h5 files, h5py. The verdicts' names are the constants below; test_judge.py has a case for each."""
import argparse, json, math, os, re, subprocess, sys, tempfile, tomllib
import numpy as np

HELPS, WORSE, SLIGHTLY, NEITHER = "helps", "CLEARLY WORSE", "slightly worse", "neither"
NEAR, SMALL, OPEN, AUTHOR, REPORT = "near the mark", "too small to count", "OPEN", "TO THE AUTHOR", "reported"
GAIN = 1 / 1.5
LIMITS = {False: (1.2, 1.5), True: (1.1, 1.25)}      # by "has a fluid": slightly worse from, clearly worse from
HERE = os.path.dirname(os.path.abspath(__file__))


class Refused(Exception):
    """The two runs may not be compared."""


def ratio(d, o):
    return 1.0 if d == o else math.inf if d == 0 else o / d

def by_ratio(x, fluid, coarse=None):
    """The verdict of a ratio option/default; coarse: the same ratio on the coarser grid, which must not say the opposite."""
    slight, worse = LIMITS[fluid]; x *= 1 + 1e-9      # a ratio of 1.5 in the numbers as printed counts as 1.5
    if x >= worse: return OPEN if coarse is not None and coarse <= GAIN else WORSE
    if x <= GAIN * (1 + 2e-9): return OPEN if coarse is not None and coarse >= worse else HELPS
    return SLIGHTLY if x >= slight and (coarse is None or coarse >= slight) else NEITHER

# The rows of section 2. Each returns (verdict, words).

def error(d, o, fluid, scatter, ref=0.0, mark=None, coarse=None):
    """Values d and o with a reference; mark: the allowed distance from it; coarse: (d, o) on the coarser grid. An error itself has ref 0."""
    if not (math.isfinite(d) and math.isfinite(o)): raise ValueError("a value is not finite: judge the end of the run instead")
    ed, eo = abs(d - ref), abs(o - ref); x = ratio(ed, eo); w = f"error x {x:.3g}"
    inside = None if mark is None else (ed <= mark, eo <= mark)
    if inside: w += f"; mark {'met' if inside[0] else 'missed'} / {'met' if inside[1] else 'missed'}"
    crossed = inside is not None and inside[0] != inside[1]
    if scatter is None: return OPEN, w + "; no scatter given, so it cannot be counted"
    if not abs(o - d) > scatter: return (NEAR if crossed else SMALL), w + f"; the values differ by {abs(o - d):.2g}, scatter {scatter:.2g}"
    if crossed: return (WORSE if inside[0] else HELPS), w
    c = None if coarse is None else ratio(abs(coarse[0] - ref), abs(coarse[1] - ref))
    return by_ratio(x, fluid, c), w + ("" if c is None else f", coarser grid x {c:.3g}")

def order(d, o, mark, error_d, error_o):
    """Orders d and o with the check's lowest order; the errors are those of the finest grid."""
    w = f"order {d:.2f} -> {o:.2f}, error x {ratio(error_d, error_o):.3g}"
    if d >= mark > o or (d - o >= 0.5 - 1e-12 and error_o >= error_d): return WORSE, w
    if o < d and 0 < error_o < error_d: w += f"; the errors would meet on a grid {(error_d / error_o) ** (1 / (d - o)):.3g} times finer"
    return REPORT, w

def constraint(d, o, fluid, largest=1.0, final=False):
    """Means over the window; largest: the largest ratio at one output."""
    x = ratio(d, o); w = f"mean x {x:.3g}, largest at one output x {largest:.3g}"
    if largest >= 2 and not final: return OPEN, w + ": repeat once at a finer spacing, that mean decides (--final)"
    return by_ratio(x, fluid), w

def end(d, o, t_d, t_o):
    """d, o: reached t_end; t_d, t_o: where they ended."""
    w = f"{'completed' if d else 'ended by itself'} at {t_d:g} / {'completed' if o else 'ended by itself'} at {t_o:g}"
    if d and not o: return WORSE, w
    if d and o: return NEITHER, w
    return (HELPS if t_o >= 1.1 * t_d else WORSE if not o and t_o <= 0.9 * t_d else NEITHER), w

def conserved(d, o, size, fluid, mark=None, floor=None):
    """Drifts of a quantity of this size. floor: (d, o), what the reset to the atmosphere took of them."""
    a, b = abs(d), abs(o); least = mark / 10 if mark else 1e-4 * abs(size); x = ratio(a, b)
    w = f"drift {d:.3g} / {o:.3g}, x {x:.3g}"
    if floor: w += f"; by the floor {floor[0]:.3g} / {floor[1]:.3g}"
    if max(a, b) < least: return SMALL, w + f"; counts from {least:.2g}"
    v = by_ratio(x, fluid)
    if floor and v != NEITHER and abs(floor[1] - floor[0]) >= 0.5 * abs(o - d): return OPEN, w + ": the difference is the floor's, no merit or fault of the option by itself"
    return v, w

def mismatch(d, o, mark=1e-3):
    return error(d, o, False, 1e-4, 0.0, mark)

def peak(d, o, ref, mark=0.42, scatter=0.4):
    """Time of the wave's peak in M."""
    v, w = error(d, o, False, scatter, ref, mark); far = abs(o - ref) - abs(d - ref); w = f"distance {far:+.3g} M; " + w
    return (WORSE if far >= 0.42 else v), w

def movement(d, o):
    w = f"moved {d:.3g} / {o:.3g}, limit 0.05"
    return (HELPS if d > 0.05 >= o else WORSE if o > 0.05 >= d else NEITHER), w

def merger_time(d, o):
    """ms, at spacing 0.75, where a choice of coordinates alone moves it by 0.257 ms. No reference exists there."""
    w = f"{d:.3f} / {o:.3f} ms, moved by {o - d:+.3f}"
    return (AUTHOR if abs(o - d) > 0.26 else REPORT), w + (" (more than 0.26)" if abs(o - d) > 0.26 else ": at most 0.26 says nothing")

def cost(d, o, unit):
    x = ratio(d, o)
    return (AUTHOR if x > 1.05 else REPORT), f"{d:.4g} / {o:.4g} {unit}, x {x:.3g}"

# May the two be compared?

KEYS = {      # name: (place in the run file, the default, the option)
    "impose_algebraic_constraints": (("evolution", "impose_algebraic_constraints"), False, True),
    "divide_by_lapse": (("evolution", "damping", "divide_by_lapse"), False, True),
    "ricci_gamma": (("evolution", "ricci_gamma"), "evolved", "from-metric"),
    "dissipation_weight": (("evolution", "dissipation_weight"), "one", "sqrt-chi"),
    "a_outer": (("fluid", "a_outer"), "extrapolate", "gradient"),
}

def flat(v, at=()):
    """Every value of a run file by its place; an empty table or list is a value too."""
    if isinstance(v, (dict, list)) and v:
        return {k: x for i, w in (v.items() if isinstance(v, dict) else enumerate(v)) for k, x in flat(w, at + (i,)).items()}
    return {at: (type(v).__name__, v)}

def differences(a, b):
    """The places where two run files (texts) differ; a key of KEYS at its default is the same as none."""
    f = [flat(tomllib.loads(t)) for t in (a, b)]
    for place, default, _ in KEYS.values():
        for g in f:
            if g.get(place, (None, None))[1] == default: del g[place]
    return {p: tuple(g.get(p, (None, "absent"))[1] for g in f) for p in {*f[0], *f[1]} if f[0].get(p) != f[1].get(p)}

def program(run):
    """(version, commit) of the one program that made the run."""
    made = [(run.attrs.get("version", "unknown"), run.attrs.get("git_commit", "unknown"))]
    text = run.attrs.get("resumed_by", ""); again = re.findall(r"version (\S+) \(git (\S+)\)", text)
    if text and len(again) != len(text.split("; ")): raise Refused(f"{run.name}: 'resumed_by' cannot be read: {text!r}")
    for v, c in made + again:
        if v == "unknown" or not re.fullmatch(r"[0-9a-f]{7,40}", c): raise Refused(f"{run.name}: the program is not known by one commit (version {v}, git {c})")
        if v != made[0][0] or not same(c, made[0][1]): raise Refused(f"{run.name}: resumed by another program ({v}, git {c}) than began it ({made[0][0]}, git {made[0][1]})")
    return made[0]

def same(a, b):
    n = min(len(a), len(b)); return a[:n] == b[:n]

def compared_by(texts, keys):
    if not keys or len(set(keys)) != len(keys): raise Refused("name each key once")
    d = differences(*texts); want = {KEYS[k][0]: k for k in keys}
    for place, (x, y) in sorted(d.items(), key=str):
        if place not in want: raise Refused(f"the run files differ in {'.'.join(map(str, place))} too: {x!r} / {y!r}")
        if (x, y) != ("absent", KEYS[want[place]][2]): raise Refused(f"{want[place]}: the first run must have the default and the second {KEYS[want[place]][2]!r}, not {x!r} / {y!r}")
    for place, k in want.items():
        if place not in d: raise Refused(f"the run files do not differ in {k}")

def comparable(a, b, keys):
    """Refused, or the words that say what is compared."""
    for r in (a, b):
        if "run_file" not in r.attrs: raise Refused(f"{r.name}: no run file in the output")
        if any(k.startswith("branch_") for k in r.attrs): raise Refused(f"{r.name}: a branch of another run")
        if not re.match(r"completed|stopped at|failed at", r.attrs.get("result", "")): raise Refused(f"{r.name}: not at its end (result: {r.attrs.get('result', 'none')!r})")
    p, q = program(a), program(b)
    if p[0] != q[0] or not same(p[1], q[1]): raise Refused(f"two programs: {p[0]}, git {p[1]} / {q[0]}, git {q[1]}")
    compared_by([r.attrs["run_file"] for r in (a, b)], keys)
    return f"one program ({p[0]}, git {p[1]}); the run files differ in {' and '.join(keys)} only"

def has_fluid(text):
    """Every run is taken to have a fluid (the stricter limit) unless its data are known to have none."""
    t = tomllib.loads(text); data = t.get("initial_data", {})
    none = data.get("kind") in ("punctures", "boson_star", "proca_star") or (data.get("kind") == "xcts" and "star" not in data)
    return "fluid" in t or not none

# Reading runs

class Run:
    """A run's output: its attributes, and series[name][column] as arrays."""
    def __init__(self, name, attrs, series): self.name, self.attrs, self.series = name, attrs, series

def read(path):
    import h5py
    s = lambda v: v.decode() if isinstance(v, bytes) else str(v)
    with h5py.File(path, "r") as f:
        return Run(path, {k: s(v) for k, v in f.attrs.items()}, {n: {c: np.asarray(x[()], float) for c, x in g.items() if x.ndim == 1} for n, g in f.items() if hasattr(g, "items") and "t" in g})

def last_time(run):
    """Where the run ended: as its result says, or else the last output."""
    m = re.search(r"\bt = ([-+0-9.eE]*\d)", run.attrs["result"]); return float(m.group(1)) if m else max(float(s["t"][-1]) for s in run.series.values() if len(s["t"]))

def window(s, column, lo, hi):
    """Times and values of a column, NaN left out."""
    t, v = s["t"], s[column]; k = (t >= lo - 1e-9) & (t <= hi + 1e-9) & np.isfinite(v); return t[k], v[k]

class Table:
    def __init__(self, fluid): self.fluid, self.rows = fluid, []
    def add(self, kind, what, verdict_words):
        self.rows.append((kind, what, *verdict_words)); print(f"{verdict_words[0]:18s} {kind:12s} {what}: {verdict_words[1]}")
    def sum_up(self):
        n = {v: sum(r[2] == v for r in self.rows) for v in (HELPS, WORSE, SLIGHTLY, NEAR, OPEN, AUTHOR)}
        print("== " + ", ".join(f"{v}: {k}" for v, k in n.items()))
        if n[WORSE]: s = "one 'clearly worse' is enough: the option cannot become the code; its other runs of the stage are not made"
        elif n[NEAR] or n[OPEN]: s = "not decided by this pair"
        elif n[HELPS]: s = "this pair speaks for the option"
        else: s = "this pair does not speak against the option"
        print("== " + s); return s

def endings(a, b, T):
    f = [r.attrs["result"].startswith("completed") for r in (a, b)]; t = [last_time(r) for r in (a, b)]; T.add("end", "end of the run", end(*f, *t)); return min(t)

def constraints(a, b, T, lo, hi, final):
    for n in sorted(s for s in a.series if s.startswith("constraint")):
        if n not in b.series: raise Refused(f"series {n} is in one run only")
        for c in [c for c in a.series[n] if c != "t"]:
            (t, x), (u, y) = (window(r.series[n], c, lo, hi) for r in (a, b)); _, i, j = np.intersect1d(t, u, return_indices=True)
            if not len(i): T.add("constraint", f"{n}.{c}", (OPEN, "no common output in the window")); continue
            x, y = abs(x[i]), abs(y[j]); T.add("constraint", f"{n}.{c}", constraint(float(x.mean()), float(y.mean()), T.fluid, max(ratio(*p) for p in zip(x, y)), final))

def kept(a, b, T, lo, hi):
    """Rest mass, with the path of the loss where the run has a budget, and the number of particles of boson and Proca stars."""
    for n, c in (("fluid", "rest_mass"), ("noether", "N"), ("noether", "Q")):
        if any(c not in r.series.get(n, {}) for r in (a, b)): continue
        v = [window(r.series[n], c, lo, hi) for r in (a, b)]; hi2 = min(x[0][-1] for x in v); v = [x[1][x[0] <= hi2 + 1e-9] for x in v]; floor = None
        if n == "fluid" and all("floor_mass" in r.series.get("fluid_interventions", {}) for r in (a, b)):
            floor = tuple(float(window(r.series["fluid_interventions"], "floor_mass", lo + 1e-6, hi2)[1].sum()) for r in (a, b))
            out = [float(window(r.series["fluid_interventions"], "outflow", lo + 1e-6, hi2)[1].sum()) for r in (a, b)]
            T.add("conserved", "rest mass through the boundary", (REPORT, f"{out[0]:.3g} / {out[1]:.3g}"))
        T.add("conserved", f"{n}.{c} to t = {hi2:g}" + ("" if n != "fluid" or floor else " (no budget: path not known)"), conserved(*(float(x[-1] - x[0]) for x in v), float(v[0][0]), T.fluid, floor=floor))

def moved(run, hi):
    s = run.series["track"]; k = s["t"] <= hi + 1e-9; return float(max(np.sqrt(sum((s[c][k] - s[c][0]) ** 2 for c in ("x1", "y1", "z1")))))

def seconds(run):
    """Seconds in the evolution alone, from the output's `timing`."""
    m = re.search(r"evolution: ([\d.]+) s", run.attrs.get("timing", "")); return float(m.group(1)) if m else None

def costs(a, b, T, same_card):
    t = [seconds(r) for r in (a, b)]
    if same_card and all(t) and not any("resumed_by" in r.attrs for r in (a, b)): T.add("cost", "evolution", cost(*t, "s"))
    else: print("time not compared (--same-card not given, no timing in the output, or a resumed run)")

# The R1 binary at M/32: marks of verification/soft-checks/plan_marks.md, scatter of verification/published-ricci/PLAN.md, section 4

M = 1.010
def common(run): return run.series[sorted(n for n in run.series if n.startswith("horizon"))[-1]]

def peak_time(run, r=30):
    w = run.series["waves"]; t = w["t"]; a = np.hypot(w[f"r{r}_l2m2_re"], w[f"r{r}_l2m2_im"]); k = int(np.nanargmax(a))
    if not 2 <= k < len(t) - 2: raise Refused(f"{run.name}: the wave's maximum is at the edge of the record")
    c = np.polyfit(t[k - 2:k + 3] - t[k], a[k - 2:k + 3], 2); return float((t[k] - c[1] / (2 * c[0])) / M)

def r1(a, b, T, mism=None, final=False):
    if endings(a, b, T) < 250 - 1e-6: print("no quantity of R1 is judged: a run did not reach t = 250"); return
    h = [common(r) for r in (a, b)]; first = [window(x, "M_H", 0, 250)[0] for x in h]
    if not all(len(t) and len(window(x, "M_H", 220, 250)[0]) for t, x in zip(first, h)): T.add("end", "common horizon", (OPEN, "missing in a run")); return
    mean = lambda c: [float(window(x, c, 220, 250)[1].mean()) for x in h]
    m = [v / M for v in mean("M_H")]; T.add("error", f"M_H/M {m[0]:.5f} / {m[1]:.5f}", error(*m, False, 0.0007, 0.95161, 0.0007))
    s = mean("chi"); T.add("error", f"spin {s[0]:.5f} / {s[1]:.5f}", error(*s, False, 0.00007, 0.68643, 0.0068643))
    j = mean("J_akv"); T.add("error", f"J {j[0]:.5f} / {j[1]:.5f}", error(*j, False, 0.001, 0.634, 0.00634))
    p = [peak_time(r) for r in (a, b)]; T.add("waves", f"peak at r = 30 {p[0]:.2f} / {p[1]:.2f} M", peak(*p, 201.06))
    if mism: T.add("waves", f"mismatch with the catalogue {mism[0]:.3g} / {mism[1]:.3g}", mismatch(*mism))
    else: T.add("waves", "mismatch with the catalogue", (OPEN, "not measured: give --roemer and --sxs"))
    constraints(a, b, T, 220, 250, final); T.add("horizon", "common horizon from", (REPORT, f"{first[0][0]:g} / {first[1][0]:g}"))

def catalogue(path, roemer, sxs):
    with tempfile.TemporaryDirectory() as d:
        csv = os.path.join(d, "w.csv"); subprocess.run([roemer, "waves", path, "--mass", "1.01", "--order", "1", "--out", csv], capture_output=True, check=True)
        o = subprocess.run([sys.executable, HERE + "/../../benchmarks/tools/compare_catalogue.py", csv, sxs, "--mass", "1.01"], capture_output=True, text=True, check=True).stdout
    return float(re.search(r"^Psi4: .*M: ([\d.e+-]+) \(shift", o, re.M).group(1))

# Numbers measured by other judges: {"key": NAME or [NAMES], "fluid": bool, "default": {"program": "VERSION COMMIT", "settings": TEXT}, "option": {...}, "rows": [...]}
# settings: the run as a run file's text, or what stands for it, in TOML. A row: {"kind": a name of ROWS, "what": words, and its arguments}.
ROWS = {"error": error, "order": order, "constraint": constraint, "end": end, "conserved": conserved, "mismatch": mismatch, "peak": peak, "movement": movement, "merger_time": merger_time, "cost": cost}

def values(v):
    keys = v["key"] if isinstance(v["key"], list) else [v["key"]]; runs = []
    for n in ("default", "option"):
        version, _, commit = v[n]["program"].partition(" "); runs.append(Run(n, {"version": version, "git_commit": commit, "run_file": v[n]["settings"], "result": "completed"}, {}))
    print(comparable(*runs, keys)); T = Table(v["fluid"])
    for r in v["rows"]:
        kind, what = r.pop("kind"), r.pop("what")
        if kind in ("error", "constraint", "conserved"): r["fluid"] = v["fluid"]
        T.add(kind, what, ROWS[kind](**r))
    return T

def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("test", choices=["check", "r1", "run", "values"]); p.add_argument("files", nargs="+"); p.add_argument("--key", action="append", choices=list(KEYS), default=[])
    p.add_argument("--from", dest="lo", type=float, default=0.0); p.add_argument("--to", dest="hi", type=float, default=math.inf); p.add_argument("--rest", action="store_true")
    p.add_argument("--merger-ms", nargs=2, type=float); p.add_argument("--final", action="store_true"); p.add_argument("--same-card", action="store_true"); p.add_argument("--roemer"); p.add_argument("--sxs")
    a = p.parse_args(argv)
    try:
        if len(a.files) != (1 if a.test == "values" else 2): p.error("values takes one file, the others two: DEFAULT.h5 OPTION.h5")
        if a.test == "values":
            with open(a.files[0]) as f: T = values(json.load(f))
            T.sum_up(); return 0
        A, B = map(read, a.files); print(comparable(A, B, a.key))
        if a.test == "check": return 0
        T = Table(has_fluid(A.attrs["run_file"])); print(f"clearly worse from {LIMITS[T.fluid][1]} on ({'with' if T.fluid else 'no'} fluid)")
        if a.test == "r1": r1(A, B, T, [catalogue(f, a.roemer, a.sxs) for f in a.files] if a.roemer and a.sxs else None, a.final)
        else:
            hi = min(a.hi, endings(A, B, T)); constraints(A, B, T, a.lo, hi, a.final); kept(A, B, T, 0.0, hi)
            if a.rest: T.add("movement", "distance from the start", movement(moved(A, hi), moved(B, hi)))
            if a.merger_ms: T.add("merger", "merger time", merger_time(*a.merger_ms))
        costs(A, B, T, a.same_card); T.sum_up(); return 0
    except Refused as e:
        print(f"REFUSED: {e}"); return 2

if __name__ == "__main__": sys.exit(main())
