"""Two builds of `matter_steps` in turns: python3 matter_steps_pairs.py OLD NEW [PAIRS] (criterion F6 of plan_step_list_matter_0.17.md).

Prints for each case the median of the ratios new/old of the processor time per step, its 95 % interval, and the largest memory of each."""
import statistics
import subprocess
import sys

old, new = sys.argv[1:3]
pairs = int(sys.argv[3]) if len(sys.argv) > 3 else 45
median = statistics.median


def run(program, case, steps, points):
    out = subprocess.run([program, "time", case, str(steps), str(points)], capture_output=True, text=True, check=True).stdout.split()
    return float(out[1]), float(out[2]), int(out[3])


def interval(ratios):
    r, n = sorted(ratios), len(ratios)
    k = max(int((n - 1.96 * n**0.5) / 2), 0)
    return r[k], r[n - 1 - k]


for case, steps, points in [("star", 8, 33), ("field", 8, 33), ("transport", 4, 25), ("grid", 16, 49)]:
    a, b = [], []
    for i in range(pairs):
        for program, seen in [(old, a), (new, b)][:: 1 if i % 2 == 0 else -1]:
            seen.append(run(program, case, steps, points))
    ratios = [y[1] / x[1] for x, y in zip(a, b)]
    low, high = interval(ratios)
    clock = median(y[0] / x[0] for x, y in zip(a, b))
    print(f"{case}: {pairs} pairs, processor time new/old {median(ratios):.4f} ({low:.4f}-{high:.4f}), old {median(x[1] for x in a):.3f} s, new {median(x[1] for x in b):.3f} s, clock {clock:.4f}, memory {max(x[2] for x in a)} and {max(x[2] for x in b)} kB", flush=True)
