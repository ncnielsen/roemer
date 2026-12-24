"""From E3's files alone (no run): the metric error at each time by grid with its order, and the slow approach to the final value.
python3 tools/shell_s3_slow.py"""
import math, os
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", "shells_s3", "runs")
F = {12: "e4_w1_n12", 16: "e4_w1_n16", 20: "e3_w1_n20", 24: "e3_w1_n24"}
d = {n: [[float(x) for x in l.split(",")] for l in open(f"{R}/{f}.csv") if l[:1].isdigit()] for n, f in F.items()}
def ls(e):
    x = [math.log(n) for n in e]; y = [math.log(v) for v in e.values()]
    mx, my = sum(x) / 4, sum(y) / 4
    return -sum((a - mx) * (b - my) for a, b in zip(x, y)) / sum((a - mx) ** 2 for a in x)
for c, name in ((1, "metric error"), (2, "constraint"), (3, "largest error on the shell")):
    print(f"\n{name}\n| t | M/12 | M/16 | M/20 | M/24 | least squares | ends | pairs |\n|---|---|---|---|---|---|---|---|")
    for t in (1, 2, 3, 5, 7, 10, 20, 40, 100):
        e = {n: d[n][t][c] for n in F}
        v = list(e.values()); k = list(e)
        print(f"| {t}M | " + " | ".join(f"{x:.2e}" for x in v) + f" | {ls(e):.2f} | {math.log(v[0] / v[3]) / math.log(2):.2f} | " + ", ".join(f"{math.log(v[i] / v[i + 1]) / math.log(k[i + 1] / k[i]):.1f}" for i in range(3)) + " |")
print("\nDecay time (M) of |error - final value| of the metric error, and of the constraint")
for n in F:
    for c in (1, 2):
        g = lambda t: abs(d[n][t][c] - d[n][100][c])
        print(n, c, [round(10 / math.log(g(t) / g(t + 10)), 1) if g(t) > g(t + 10) > 0 else None for t in (20, 30, 40, 50, 60)])
