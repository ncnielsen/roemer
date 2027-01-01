"""damping.py TODAY.csv HALF.csv DOUBLE.csv: the rates and the word of PLAN.md, "The strength of the damping". Columns: t, constraint, metric_error, irreducible_mass."""
import csv, math, sys


def rows(path):
    with open(path) as f: return [(float(r["t"]), float(r["metric_error"])) for r in csv.DictReader(l for l in f if not l.startswith("#"))]


def rate(d, a, b, c):
    """ln of the mean over b..c divided by the mean over a..b, per M; None if the run ended before c or is not finite."""
    if d[-1][0] < c - 1e-9: return None
    mean = lambda lo, hi: (lambda v: sum(v) / len(v))([e for t, e in d if lo < t <= hi])
    r = math.log(mean(b, c) / mean(a, b)) / (c - b)
    return r if math.isfinite(r) else None


LATE, EARLY = (280, 640, 1000), (100, 280, 460)


def word(today, half, double):
    t, h, t2, d = rate(today, *LATE), rate(half, *LATE), rate(today, *EARLY), rate(double, *EARLY)
    show = lambda x: "none" if x is None else f"{x:+.2e}"
    print(f"280-640-1000M: today {show(t)}, half {show(h)}\n100-280-460M: today {show(t2)}, double {show(d)}")
    if h is None or d is None: return "not decided: a run ended early"
    slower, faster = h <= 0.25 * t, d >= 2 * max(t, t2)
    return {(True, True): "the edge with the damping", (False, False): "not this cause"}.get((slower, faster), "not decided")


if __name__ == "__main__": print("word:", word(*(rows(p) for p in sys.argv[1:4])))
