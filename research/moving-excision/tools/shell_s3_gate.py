"""One yes-or-no answer per run, for results/shells_s3/run_C.sh: python3 tools/shell_s3_gate.py <holds|fails> <file.csv> ...
The marks of docs/plan_shells_s3_rest.md: "stable" (finite to 100M; for both measures the maximum over 80-100M at most twice that over 30-50M) and, for a run
with a kicked twin, "the kick" (the difference over 80-100M no larger than over 30-50M). `holds`: every run meets them. `fails`: every run misses at least one.
Exit 0: so it is. 1: not so. 2: a run is missing or unfinished, so nothing can be said."""
import math, sys

want, verdict = sys.argv[1], 0
assert want in ("holds", "fails") and len(sys.argv) > 2
for f in sys.argv[2:]:
    try:
        L = open(f).read().splitlines()
    except OSError:
        L = [""]
    d = [[float(x) for x in l.split(",")] for l in L if l[:1].isdigit()]
    if L[-1].startswith("# stopped"):
        ok, why = False, L[-1][2:]
    elif L[-1].startswith("# completed") and d and d[-1][0] >= 100:
        top = lambda c, a, b: max(r[c] for r in d if a <= r[0] <= b)
        q = [top(c, 80, 100) / top(c, 30, 50) for c in (1, 2)]
        ok = all(math.isfinite(x) and x <= 2 for x in q)
        why = f"ratios metric, constraint {q[0]:.3f}, {q[1]:.3f}"
        if d[-1][7] > 0:
            a, b = top(7, 30, 50), top(7, 80, 100)
            ok = ok and b <= a
            why += f"; kick {a:.2e} at 30-50M, {b:.2e} at 80-100M"
    else:
        print(f"{f}: missing or unfinished")
        verdict = 2
        continue
    print(f"{f}: {'meets the marks' if ok else 'FAILS'} ({why})")
    if ok != (want == "holds") and verdict == 0:
        verdict = 1
sys.exit(verdict)
