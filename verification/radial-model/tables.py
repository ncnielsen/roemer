"""The tables of RESULTS.md and the controls K3, K4, K6, from results/*.jsonl. Judges by PLAN.md. python3 tables.py"""
import json
import os
import numpy as np

here = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results/")
load = lambda n: [json.loads(x) for x in open(here + n + ".jsonl")] if os.path.exists(here + n + ".jsonl") else []
key = lambda a: (a["edge"], a["damping"], a["R"])
main, points, inner, times = load("main"), load("points"), load("inner"), load("time")


def near(a, b):
    """K3: 5 % in rate and frequency; rates below 2e-5 absolutely, to 1e-5."""
    f = lambda x, y: abs(x - y) <= (1e-5 if max(abs(x), abs(y)) < 2e-5 else 0.05 * max(abs(x), abs(y)))
    return f(a["rate"], b["rate"]) and f(a["freq"], b["freq"])


def far(a, b):
    return f"{100 * (b['rate'] / a['rate'] - 1):+.1f}/{100 * (b['freq'] / a['freq'] - 1) if a['freq'] > 1e-9 else 0:+.1f} %"


time = {key(t): np.array(t["rows"]) for t in times}
fine = {key(a): a for a in main if a["N"] == 96}
coarse = {key(a): a for a in main if a["N"] == 64}
print("| R | edge | damping | rate of the leading mode | growth time | period | largest at | half inside | kappa | neutral | metric error 1000M/100M, 10000M/1000M | K3 | K4 | K6 | word |")
print("|" + "---|" * 15)
for k in sorted(fine, key=lambda k: (k[2], k[0], k[1])):
    a = fine[k]; m = a["modes"][0]
    k3 = near(m, coarse[k]["modes"][0])
    p = [x for x in points if key(x) == k and (k[0] == "E1" or x["sigma"] == 0.5)]
    i = [x for x in inner if key(x) == k]
    k4, k6 = (near(m, x[0]["modes"][0]) if x else None for x in (p, i))
    t = time.get(k)
    ratio = f"{t[t[:, 0] == 1000][0, 1] / t[t[:, 0] == 100][0, 1]:.2g}, {t[t[:, 0] == 10000][0, 1] / t[t[:, 0] == 1000][0, 1]:.2g}" if t is not None else ""
    r, nn = m["rate"], len(a["neutral"])
    word = "grows" if r > 1e-4 else "grows slowly" if r > 1e-5 else "stable" if not nn else "stable, offset" if t is not None and t[-1, 1] < 2 * t[t[:, 0] == 1000][0, 1] else "drifts"
    if not (k3 and k4):
        word = f"undecided ({word})"
    say = lambda ok, x: "-" if ok is None else ("met " if ok else "MISSED ") + far(m, x)
    print(f"| {k[2]:g} | {k[0]} | {k[1]} | {r:+.3e} | {1 / r if r > 1e-5 else float('nan'):.0f} | {2 * np.pi / m['freq'] if m['freq'] > 1e-9 else float('inf'):.0f} | {m['peak']:.1f} | {m['half']:.1f} | {m['kappa']:.3g} | {nn} | {ratio} | {say(k3, coarse[k]['modes'][0])} | {say(k4, p[0]['modes'][0] if p else m)} | {say(k6, i[0]['modes'][0] if i else m)} | {word} |")
print("\nE1f and first-order runs on points:\n\n| R | edge | damping | method | N | dissipation | leading rate | frequency | kappa | leading with frequency below 1 |\n|" + "---|" * 10)
for x in points:
    if x["edge"] != "E1":
        m = x["modes"][0]; s = [q for q in x["modes"] if q["freq"] < 1]
        print(f"| {x['R']:g} | {x['edge']} | {x['damping']} | {x['method']} | {x['N']} | {x['sigma']} | {m['rate']:+.3e} | {m['freq']:.4f} | {m['kappa']:.3g} | {s[0]['rate'] if s else float('nan'):+.3e}, {s[0]['freq'] if s else float('nan'):.4f} |")
print("\nDistance of the edge, damping D1 (not in the plan):\n\n| edge | inner edge | R | rate | growth time | period | kappa |\n|" + "---|" * 7)
for x in load("distance"):
    m = x["modes"][0]
    print(f"| {x['edge']} | {x['inner']} | {x['R']:g} | {m['rate']:+.3e} | {1 / m['rate'] if m['rate'] > 1e-5 else float('nan'):.0f} | {2 * np.pi / m['freq'] if m['freq'] > 1e-9 else float('inf'):.0f} | {m['kappa']:.3g} |")
print("\nConstant damping of other strengths, R = 32 (not in the plan):\n\n| edge | gamma_0 | rate | growth time | period | kappa | neutral |\n|" + "---|" * 7)
for x in load("strength"):
    m = x["modes"][0]
    print(f"| {x['edge']} | {x['damping']:g} | {m['rate']:+.3e} | {1 / m['rate'] if m['rate'] > 1e-5 else float('nan'):.0f} | {2 * np.pi / m['freq'] if m['freq'] > 1e-9 else float('inf'):.0f} | {m['kappa']:.3g} | {len(x['neutral'])} |")
