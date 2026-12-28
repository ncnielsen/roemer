"""Two builds of `star_memory` compared: python3 star_memory.py OLD NEW [SECONDS] [quick] [CASE...] (criteria M1, M2, M3 and M5 of plan_card_memory_0.17.md).

SECONDS: the time for the pairs of each case (default 20; 0: no timing). For each case: the values that differ after four steps, the memory of each, and the median of the ratios new/old of the time per step with
its 95 % interval. In the timing both programs are alive, each with its star on the card, and step in turns."""
import os
import statistics
import subprocess
import sys
import tempfile

old, new = sys.argv[1:3]
quick = ["quick"] if "quick" in sys.argv else []
CASES = ["star", "field", "leakage", "transport", "fixed", "grid", "streamed"]
seconds = next((float(a) for a in sys.argv[3:] if a not in ["quick", *CASES]), 20.0)
LIMIT = 1 / 0.98
median = statistics.median


def interval(r):
    r, n = sorted(r), len(r)
    k = max(int((n - 1.96 * n**0.5) / 2), 0)
    return r[k], r[n - 1 - k]


def values(program, case, folder):
    path = os.path.join(folder, "values")
    out = subprocess.run([program, "values", case, path, *quick], capture_output=True, text=True)
    if out.returncode:
        sys.exit(f"{program} {case}: {out.stderr}")
    with open(path, "rb") as f:
        v = memoryview(f.read()).cast("Q")
    return v, [int(x) for x in out.stdout.split()]


def seconds_of(p, steps):
    p.stdin.write(f"{steps}\n")
    p.stdin.flush()
    return float(p.stdout.readline())


def times(case):
    both = [subprocess.Popen([p, "time", case, *quick], stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True) for p in (old, new)]
    steps = max(1, round(0.1 / seconds_of(both[0], 1)))
    a, b, spent = [], [], 0.0
    while len(a) < 16 or len(a) % 2 or spent < seconds:
        order = [(both[0], a), (both[1], b)][:: 1 if len(a) % 2 == 0 else -1]
        for p, seen in order:
            seen.append(seconds_of(p, steps))
        spent += steps * (a[-1] + b[-1])
    for p in both:
        p.stdin.close()
        p.wait()
    return a, b


print("| case | values | that differ | emulated card at the end, old and new, bytes | at most, old and new | driver's figure, old and new, MB | copied to the card and back, old and new, MB | step, old, ms | ratio new/old | 95 % interval | pairs |")
print("|---|---|---|---|---|---|---|---|---|---|---|")
wrong, slow = 0, []
for case in [c for c in CASES if c in sys.argv[3:]] or CASES:
    with tempfile.TemporaryDirectory() as folder:
        (x, m), (y, k) = values(old, case, folder), values(new, case, folder)
    if len(x) != len(y):
        sys.exit(f"{case}: {len(x)} and {len(y)} values")
    differ = sum(p != q for p, q in zip(x, y)) if x != y else 0
    wrong += differ
    mb = [round(v / 1e6) for v in (m[2], k[2], m[3], m[4], k[3], k[4])]
    line = f"| {case} | {len(x)} | {differ} | {m[0]}, {k[0]} | {m[1]}, {k[1]} | {mb[0]}, {mb[1]} | {mb[2]} and {mb[3]}, {mb[4]} and {mb[5]} |"
    if seconds == 0:
        print(line, "– | – | – | 0 |", flush=True)
        continue
    a, b = times(case)
    r = [q / p for p, q in zip(a, b)]
    low, high = interval(r)
    if median(r) > LIMIT:
        slow.append(case)
    print(line, f"{1e3 * median(a):.2f} | {median(r):.4f} | {low:.4f}-{high:.4f} | {len(r)} |", flush=True)
print(f"\nM1, no value differs: {'met' if wrong == 0 else 'NOT met'}")
if seconds:
    print(f"M3, the ratio of the times at most {LIMIT:.4f}: {'met' if not slow else 'NOT met: ' + ', '.join(slow)}")
sys.exit(wrong > 0)
