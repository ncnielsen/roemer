#!/usr/bin/env python3
"""The tables and the criteria of PLAN.md from results/. Written before the evolutions were looked at."""
import math, pathlib, re

R = pathlib.Path(__file__).parent / "results"
WAYS = ["mean", "four_point", "from_points"]
NAME = {"mean": "today", "four_point": "four cells", "from_points": "candidate"}


def static(name):
    out = {}
    for line in (R / f"{name}.txt").read_text().splitlines():
        m = re.match(r"\s*(.+?)\s{1,}(mc|wenoz|-)\s+(mean|four_point|from_points)\s+(\S+) (\S+) (\S+)", line)
        if m:
            out[m[1], m[2], m[3]] = [float(m[k]) for k in (4, 5, 6)]
    return out


def runs():
    out = {}
    for f in sorted(R.glob("*-*.txt")) + sorted(R.glob("*_*.txt")):
        for line in f.read_text().splitlines():
            if line.startswith("RESULT"):
                w = line.split()
                v = {w[i]: float(w[i + 1]) for i in range(5, len(w) - 1, 2)}
                out[w[1], float(w[4]), w[3], w[2]] = v
    return out


def ratio(a, b):
    return abs(a) / abs(b) if b else math.inf


def main():
    print("## One evaluation: ratios to today at h = 0.5, 0.25, 0.125")
    for name in ("force", "rates", "stress"):
        if not (R / f"{name}.txt").exists():
            continue
        s = static(name)
        for (q, sch, way), v in s.items():
            base = s[q, sch, "mean"]
            print(f"| {q} | {sch} | {NAME[way]} | " + " | ".join(f"{x:.2e}" for x in v) + " | " + ", ".join(f"{ratio(x, b):.2f}" for x, b in zip(v, base)) + f" | {math.log2(v[1] / v[2]):.2f} |")
    r = runs()
    print("\n## Evolutions: value (ratio to today)")
    keys = sorted({k[:3] for k in r}, key=lambda k: (k[0], k[2], -k[1]))
    cols = ["drift", "oscillation", "mean_density", "mass", "H", "M"]
    print("| run | h | scheme | way | " + " | ".join(cols) + " | resets | s/step |")
    for k in keys:
        base = r.get((*k, "mean"))
        for way in WAYS:
            v = r.get((*k, way))
            if not v or not base:
                continue
            # (ρ at the origin says nothing about a star that passes it)
            c = [f"{v[x]:+.2e} ({ratio(v[x], base[x]):.2f})" if x in v and not (k[0] == "moving" and x in ("drift", "oscillation")) else "" for x in cols]
            print(f"| {k[0]} | {k[1]} | {k[2]} | {NAME[way]} | " + " | ".join(c) + f" | {int(v.get('resets', 0))} | {v['seconds_per_step']:.2f} |")
    print("\n## Misses of criteria 7 (rest mass), 8 (oscillation, constraints), 10 (resets), run by run")
    for way in WAYS[1:]:
        n = 0
        for k in keys:
            v, b = r.get((*k, way)), r.get((*k, "mean"))
            if not v or not b:
                continue
            n += 1
            bad = [f"mass {ratio(v['mass'], b['mass']):.2f}"] if abs(v["mass"]) > 1e-5 and ratio(v["mass"], b["mass"]) > 1.1 else []
            bad += [f"{x} {ratio(v[x], b[x]):.2f}" for x in ("oscillation", "H", "M") if x in v and b.get(x) and ratio(v[x], b[x]) > 1.05 and not (k[0] == "moving" and x == "oscillation")]
            bad += [f"resets {int(b['resets'])} -> {int(v['resets'])}"] if v.get("resets", 0) > b.get("resets", 0) else []
            if bad:
                print(f"{NAME[way]}: {k[0]} {k[2]} {k[1]}: " + ", ".join(bad))
        print(f"{NAME[way]}: {n} runs judged")
    print("\n## Order of the drift (<rho> for the moving star) between two spacings")
    for c, sch in sorted({(k[0], k[2]) for k in r}):
        q = "mean_density" if c == "moving" else "drift"
        hs = sorted({k[1] for k in r if (k[0], k[2]) == (c, sch)}, reverse=True)
        for h, f in zip(hs, hs[1:]):
            o = []
            for way in WAYS:
                a, b = r.get((c, h, sch, way)), r.get((c, f, sch, way))
                o.append(f"{NAME[way]} {math.log(ratio(a[q], b[q])) / math.log(h / f):.2f}" if a and b else f"{NAME[way]} -")
            print(f"{c:13} {sch:6} {h} to {f}: " + ", ".join(o))


main()
