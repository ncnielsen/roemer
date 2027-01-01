"""Judges stage S3 in motion by docs/plan_shells_s3_motion.md. No numpy needed.
  python3 tools/shell_s3_motion_judge.py [DIR]                       everything that is there
  python3 tools/shell_s3_motion_judge.py DIR gate <rule> <speed> <n> one answer for run_motion.sh. Exit 0: the criterion is met (for a control: it fails, as it must).
                                                                     1: it is not. 2: a run is missing or unfinished.
Rules: f2, f5 (speed 0: "stable"; else C1's second point), kick, f4, f3a, f3b, f3c, f6. The variant is w2. Nothing here may be changed after a judged run."""
import glob, math, os, re, sys

COL = {k: i for i, k in enumerate("t metric constraint shell_max shell_max_r box_max edge kick ring_metric ring_constraint mass place_x place released wall".split())}
args = sys.argv[1:]
DIR = args[0] if args else os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", "shells_s3_motion", "runs")
runs = {}
for f in glob.glob(os.path.join(DIR, "*.csv")):
    m = re.match(r"(f\d[abck]?)_w2_v([\d.]+)_n(\d+)\.csv", os.path.basename(f))
    L = open(f).read().splitlines()
    if m and L and L[-1].startswith(("# completed", "# stopped")):
        runs[m[1], float(m[2]), int(m[3])] = ([[float(x) for x in l.split(",")] for l in L if l[:1].isdigit()], L[-1][2:])
# the unkicked half of f5k is f5
for (t, v, n), r in list(runs.items()):
    if t == "f5k":
        runs.setdefault(("f5", v, n), r)


def part(r, c, a, b):
    """Readings from a to b; the last reading of a run lies up to one interval beyond its end."""
    last = r[0][-1][0]
    return [x[COL[c]] for x in r[0] if a <= x[0] <= b or (x[0] == last and b <= last < b + 0.8)]


def top(r, c, a, b):
    w = part(r, c, a, b)
    return max(w) if w and all(map(math.isfinite, w)) else math.nan


def rms(r, c, a, b):
    w = part(r, c, a, b)
    return math.sqrt(sum(x * x for x in w) / len(w)) if w else math.nan


def mean(r, c, a, b):
    w = part(r, c, a, b)
    return sum(w) / len(w) if w else math.nan


def whole(r, end):
    return r[1].startswith("completed") and r[0][-1][0] >= end - 1e-6


def order(ns, es):
    return math.log(es[0] / es[-1]) / math.log(ns[-1] / ns[0])


def fit(ns, es):
    x, y = [math.log(n) for n in ns], [math.log(e) for e in es]
    mx, my = sum(x) / len(x), sum(y) / len(y)
    s = -sum((a - mx) * (b - my) for a, b in zip(x, y)) / sum((a - mx) ** 2 for a in x)
    return s, [math.exp(b - (my - s * (a - mx))) for a, b in zip(x, y)]


def stable(r):
    if not whole(r, 100):
        return False, r[1]
    q = [top(r, c, 80, 100) / top(r, c, 30, 50) for c in ("metric", "constraint")]
    return all(x <= 2 for x in q), f"80-100M over 30-50M: metric {q[0]:.3f}, constraint {q[1]:.3f}"


def bounded(r):
    if not whole(r, 100):
        return False, r[1]
    at = min(r[0], key=lambda x: abs(x[0] - 50))[COL["constraint"]]
    q = top(r, "constraint", 50, 100) / at
    return q <= 2, f"largest constraint over 50-100M is {q:.3f} times its value at 50M"


def kick(r):
    if not whole(r, 100):
        return False, r[1]
    a, b = top(r, "kick", 30, 50), top(r, "kick", 80, 100)
    return b <= a, f"kick {a:.2e} over 30-50M, {b:.2e} over 80-100M"


def harmonic(r):
    if not whole(r, 50):
        return False, r[1]
    late = [x for x in r[0] if x[0] >= 40]
    mass = max(abs(x[COL["mass"]] - 1) if math.isfinite(x[COL["mass"]]) else math.inf for x in late)
    place = max(x[COL["place"]] if math.isfinite(x[COL["place"]]) else math.inf for x in r[0])
    q = [mean(r, c, 40, 50) / mean(r, c, 15, 25) for c in ("ring_constraint", "ring_metric")]
    ok = [mass <= 0.01, place <= 0.1, q[0] <= 3, q[1] <= 3]
    return all(ok), f"mass off by at most {100 * mass:.3f} % ({ok[0]}); place by {place:.2e}M ({ok[1]}); 40-50 over 15-25: constraint {q[0]:.3f} ({ok[2]}), metric {q[1]:.3f} ({ok[3]})"


def check(rule, v, n):
    """(answer or None, words)"""
    need = {"f2": [("f2", v, n)], "f5": [("f5", v, n)], "kick": [("f5k", v, n)], "f4": [("f4", v, n)], "f3b": [("f3b", v, n)], "f6": [("f6", v, n), ("f5", v, n)],
            "f3a": [(t, v, k) for t in ("f3a", "f2") for k in (12, 16)], "f3c": [(t, v, k) for t in ("f3c", "f5") for k in (12, 16)]}[rule]
    if any(k not in runs for k in need):
        return None, "missing or unfinished"
    r = [runs[k] for k in need]
    if rule == "f2" or (rule == "f5" and v == 0):
        return stable(r[0])
    if rule == "f5":
        return bounded(r[0])
    if rule == "kick":
        return kick(r[0])
    if rule == "f4":
        return harmonic(r[0])
    if rule == "f3b":
        a, b = stable(r[0]), kick(r[0])
        return not (a[0] and b[0]), f"{a[1]}; {b[1]}"
    if rule == "f6":
        ok, w = bounded(r[0])
        q = [rms(r[0], c, 50, 100) / rms(r[1], c, 50, 100) for c in ("metric", "constraint")]
        return ok and max(q) <= 1.5, f"{w}; over the moving window's errors: metric {q[0]:.3f}, constraint {q[1]:.3f}"
    c, a, b = ("metric", 50, 100) if rule == "f3a" else ("constraint", 25, 50)
    if not all(whole(x, b) for x in r[:2]):
        return True, "the control broke off: " + "; ".join(x[1] for x in r[:2])
    e = [rms(x, c, a, b) for x in r]
    o, q = order([12, 16], e[:2]), e[1] / e[3]
    return o < 3 and q >= 2, f"{c}: {e[0]:.2e}, {e[1]:.2e}, order {o:.2f}; on M/16 {q:.1f} times the sound run's"


if len(args) > 1:
    ok, words = check(args[2], float(args[3]), int(args[4]))
    print(f"{args[2]} v = {args[3]} M/{args[4]}: {'no answer' if ok is None else 'yes' if ok else 'NO'} ({words})")
    sys.exit(2 if ok is None else 0 if ok else 1)

NAMES = {"f2": "F2, shell alone: stable", "f3a": "F3a, advection 1 % slow: fails as it must", "f3b": "F3b, signals enter: fails as it must", "f3c": "F3c, late release: fails as it must",
         "f4": "F4, harmonic hole: criteria 1 to 4", "f5": "F5: at speed 0 stable, else C1's second point", "kick": "F5k: the kick does not grow", "f6": "F6, long box"}
for rule, name in NAMES.items():
    t = {"kick": "f5k"}.get(rule, rule)
    keys = sorted((v, n) for (x, v, n) in runs if x == t)
    if rule in ("f3a", "f3c"):
        keys = sorted({(v, 16) for v, _ in keys})
    if keys:
        print(f"\n## {name}")
    for v, n in keys:
        ok, w = check(rule, v, n)
        print(f"v = {v}, M/{n}: {'no answer' if ok is None else 'yes' if ok else 'NO'}; {w}; {runs[t, v, n][1] if (t, v, n) in runs else ''}")
for t, cols, a, b, name in (("f2", ("metric", "constraint"), 50, 100, "F2 (reported only)"), ("f4", ("ring_metric", "ring_constraint"), 40, 50, "F4"), ("f5", ("metric", "constraint"), 50, 100, "F5, C1's first point (metric; the constraint is reported)")):
    for v in sorted({v for x, v, _ in runs if x == t}):
        ns = sorted(n for x, u, n in runs if x == t and u == v and whole(runs[x, u, n], b))
        if len(ns) < 2:
            continue
        print(f"\n## Orders, {name}, v = {v}")
        for c in cols:
            e = [(mean if t == "f4" else rms)(runs[t, v, n], c, a, b) for n in ns]
            s, line = fit(ns, e)
            ends = order(ns, e)
            words = f"{c}: {', '.join(f'{x:.2e}' for x in e)} on {ns}; least squares {s:.2f}, ends {ends:.2f}, pairs {', '.join(f'{order(ns[i:i + 2], e[i:i + 2]):.2f}' for i in range(len(ns) - 1))}; from the line {', '.join(f'{x:.2f}' for x in line)}"
            if any(not 0.8 <= x <= 1.25 for x in line):
                words += " **ODD GRID**"
            if c == "metric" and t == "f5" and v > 0 and ns == [12, 16, 24]:
                words += f"; order at least 3: {'MET' if min(s, ends) >= 3 else 'MISSED'}"
            if c == "ring_metric" and 12 in ns and 24 in ns:
                q = e[ns.index(12)] / e[ns.index(24)]
                words += f"; M/12 over M/24: {q:.1f}, at least 4: {'MET' if q >= 4 else 'MISSED'}"
            if t == "f5" and c == "metric":
                g = [top(runs[t, v, n], c, 80, 100) / top(runs[t, v, n], c, 30, 50) for n in ns]
                words += f"; growth 30-50M to 80-100M {', '.join(f'{x:.2f}' for x in g)}{' **ABOVE 2**' if max(g) > 2 else ''}"
            print(words)
