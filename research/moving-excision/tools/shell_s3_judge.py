"""Judges stage S3 at rest by docs/plan_shells_s3_rest.md: python3 tools/shell_s3_judge.py   (no numpy needed)
Stable: finite to 100M, and for both measures the maximum over 80-100M at most twice that over 30-50M. Order: RMS over 50-100M, least squares over
all grids and coarsest to finest, each >= 3 for both measures. Odd grids: measured error over the fitted line's value, named beyond 1.25 or
below 0.8, with the order without that grid. Kick: the largest difference over 80-100M against that over 30-50M."""
import glob, math, os, re

R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", "shells_s3", "runs")
runs = {}
for f in glob.glob(os.path.join(R, "*.csv")):
    m = re.match(r"(e\d\w*)_(w\d)_n(\d+)\.csv", os.path.basename(f))
    if m:
        L = open(f).read().splitlines()
        runs.setdefault((m[1], m[2]), {})[int(m[3])] = ([[float(x) for x in l.split(",")] for l in L if l[:1].isdigit()], [l[2:] for l in L if l[0] == "#"][-1])
# E3's runs are the unkicked halves of e4, E6's of e6k
for v in {k[1] for k in runs}:
    for twin, plain in (("e4", "e3"), ("e6k", "e6")):
        for n, r in runs.get((twin, v), {}).items():
            runs.setdefault((plain, v), {}).setdefault(n, r)

def top(d, c, a, b):
    return max((r[c] for r in d if a <= r[0] <= b), default=math.nan)

def fit(ns, es):
    x, y = [math.log(n) for n in ns], [math.log(e) for e in es]
    mx, my = sum(x) / len(x), sum(y) / len(y)
    s = -sum((a - mx) * (b - my) for a, b in zip(x, y)) / sum((a - mx) ** 2 for a in x)
    return s, [math.exp(b - (my - s * (a - mx))) for a, b in zip(x, y)]

for (t, v), g in sorted(runs.items()):
    print(f"\n## {t} {v}")
    good = []
    for n in sorted(g):
        d, s = g[n]
        end = d[-1][0]
        q = [top(d, c, 80, 100) / top(d, c, 30, 50) for c in (1, 2)] if end >= 100 else []
        ok = bool(q) and max(q) <= 2
        good += [n] if end >= 100 else []
        k = f"; kick, 30-50M {top(d, 7, 30, 50):.2e}, 80-100M {top(d, 7, 80, 100):.2e}: {'passes' if top(d, 7, 80, 100) <= top(d, 7, 30, 50) else 'FAILS'}" if q and d[-1][7] > 0 else ""
        print(f"M/{n}: {'stable' if ok else 'NOT STABLE' if q or 'stopped' in s else 'unfinished'}; ratios metric, constraint {', '.join(f'{x:.3f}' for x in q)}; end {d[-1][1]:.3e}, {d[-1][2]:.3e}; least inward speed at the edge {min(r[6] for r in d):.4f}{k}; {s}")
    if len(good) < 2:
        continue
    for c, name in ((1, "metric"), (2, "constraint")):
        e = [math.sqrt(sum(r[c] ** 2 for r in w) / len(w)) for w in ([r for r in g[n][0] if 50 <= r[0] <= 100] for n in good)]
        s, dep = fit(good, e)
        ends = math.log(e[0] / e[-1]) / math.log(good[-1] / good[0])
        pairs = [math.log(a / b) / math.log(q / p) for a, b, p, q in zip(e, e[1:], good, good[1:])]
        w = max(range(len(good)), key=lambda i: abs(math.log(dep[i])))
        odd = ""
        if len(good) > 2:
            odd = f"; furthest from the line M/{good[w]} ({dep[w]:.2f})"
            if not 0.8 <= dep[w] <= 1.25:
                o = [i for i in range(len(good)) if i != w]
                odd += f" **ODD**, order without it {fit([good[i] for i in o], [e[i] for i in o])[0]:.2f}"
        print(f"{name}: errors {', '.join(f'{x:.2e}' for x in e)} on {good}; least squares {s:.2f}, ends {ends:.2f}, pairs {', '.join(f'{x:.2f}' for x in pairs)}; from the line {', '.join(f'{x:.2f}' for x in dep)}{odd}; mark {'met' if len(good) > 2 and min(s, ends) >= 3 else 'not met' if len(good) > 2 else 'needs three grids'}")
