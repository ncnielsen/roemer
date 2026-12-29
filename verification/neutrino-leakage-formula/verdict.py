#!/usr/bin/env python3
"""verdict.py: reads results/star*.json and prints the tables of RESULTS.md and the verdicts by the rule of PLAN.md."""
import json, os
import numpy as np

here = os.path.dirname(os.path.abspath(__file__))
R = [json.load(open(f"{here}/results/star{i}.json")) for i in range(1, 10)]
V, REF = ("K6", "L3", "L6"), {"T1": ("T1_0.01", "T1_0.02"), "T2": ("T2_0.01", "T2_0.02"), "S": ("S_0.02", "S_0.04"), "T3": ("T3_0.01", "T3_0.02")}
A = np.array
ref = lambda s, k: A(s[REF[k][0]]["NL"])
lk = lambda s, v: A(s["leak_0.01"][v])
dist = lambda a, b: float(np.sqrt(np.mean(np.log(a / b) ** 2)))
row = lambda x, f="{:.2f}": " | ".join(f.format(v) for v in x)

print("## Checks 4, 5, 6: largest change with half the steps; moments against rays")
bad = set()
for i, s in enumerate(R):
    c = {k: float(np.max(abs(A(s[b]["NL"]) / A(s[a]["NL"]) - 1))) for k, (a, b) in REF.items()}
    r = {k: s[a]["rays"] for k, (a, _) in REF.items()}
    l = max(float(np.max(abs(A(s["leak_0.02"][v]) / lk(s, v) - 1))) for v in V)
    print(s["star"], "| half steps", {k: f"{v:.1e}" for k, v in c.items()}, "| rays", {k: f"{v:.1e}" for k, v in r.items()}, f"| leakage {l:.1e} | capped {s['T1_0.01']['capped']:.2f} | iterations {[s[a]['iterations'] for a, _ in REF.values()]}")
    bad |= {(i, k) for k in REF if c[k] >= 1e-2 or r[k] >= 5e-3}
print("dropped:", bad or "none")
print("K6 on the matter's clock, star 1 and 8:", A(R[0]["K6_local"])[1], A(R[7]["K6_local"]))

print("\n## Transport at infinity: L in 1e52 erg/s, mean energies in MeV")
for s in R:
    for k in REF:
        a = ref(s, k)
        print(f"| {s['star']} | {k} | {row(a[1] / 1e52, '{:.3g}')} | {row(a[1] / a[0] / 1.602176634e-6, '{:.1f}')} | {a[1].sum() / 1e52:.3g} |")

print("\n## Leakage over transport: L of nu_e, anti-nu_e, nu_x; mean energies; total; E of L; E of the mean energies")
E = {}
for k in REF:
    print("reference", k)
    for i, s in enumerate(R):
        for v in V:
            a, t = lk(s, v), ref(s, k)
            q = a / t
            E[i, v, k] = dist(a[1], t[1])
            print(f"| {s['star']} | {v} | {row(q[1])} | {row(q[1] / q[0])} | {a[1].sum() / t[1].sum():.2f} | {E[i, v, k]:.2f} | {dist(q[1], q[0]):.2f} |")

print("\n## Verdicts")
def rule(x, y, k, e=E, label=""):
    use = [i for i in range(1, 9) if (i, k) not in bad]
    d = A([e[i, y, k] - e[i, x, k] for i in use])
    nx, ny = int((d >= 0.10).sum()), int((-d >= 0.10).sum())
    mx, my = np.median([e[i, x, k] for i in use]), np.median([e[i, y, k] for i in use])
    need = 6 if len(use) == 8 else int(np.ceil(0.75 * len(use)))
    w = x if nx >= need and ny <= 1 and my - mx >= 0.10 else y if ny >= need and nx <= 1 and mx - my >= 0.10 else "undecided"
    if len(use) < 5:
        w = "undecided"
    print(f"{label}{k}: {x} nearer on {nx}, {y} on {ny}, undecided {len(use) - nx - ny}; medians {mx:.3f}, {my:.3f} -> {w}")
    return w
for x, y in (("K6", "L3"), ("K6", "L6"), ("L3", "L6")):
    w = {k: rule(x, y, k) for k in REF}
    v = w["T1"] if w["T1"] == w["T2"] else "undecided"
    if v != "undecided" and w["S"] not in (v, "undecided"):
        v = "undecided (S says the opposite)"
    elif v != "undecided":
        v += " (confirmed)" if w["S"] == v else " (not confirmed with the energy resolved)"
    print(f"  {x} against {y}: {v}")

print("\n## Without a criterion")
print("one species at a time, |ln ratio| of L, K6 against L3, stars 2 to 9 (nearer by 0.10):")
for k in REF:
    for sp, nm in enumerate(("nu_e", "anti-nu_e", "nu_x")):
        d = A([abs(np.log(lk(s, "L3")[1, sp] / ref(s, k)[1, sp])) - abs(np.log(lk(s, "K6")[1, sp] / ref(s, k)[1, sp])) for s in R[1:]])
        print(f"  {k} {nm}: K6 on {(d >= .1).sum()}, L3 on {(d <= -.1).sum()}")
print("median |ln| of the total cooling, stars 2 to 9:", {k: {v: round(float(np.median([abs(np.log(lk(s, v)[1].sum() / ref(s, k)[1].sum())) for s in R[1:]])), 3) for v in V} for k in REF})
print("best factors (factor, E there):")
for s in R:
    print("  ", s["star"], {k: [round(x, 2) for x in v] for k, v in s["best"].items()})
for k in R[0]["best"]:
    f = np.log([s["best"][k][0] for s in R[1:]])
    print(f"   {k}: geometric mean {np.exp(f.mean()):.2f}, scatter a factor {np.exp(f.std(ddof=1)):.2f}, {np.exp(f.min()):.2f} to {np.exp(f.max()):.2f}; median E there {np.median([s['best'][k][1] for s in R[1:]]):.2f}")
print("the layer (mean with K6's light as weight; nu_e, anti-nu_e, nu_x):")
for s in R:
    print("  ", s["star"], {k: np.round(np.ravel(v), 3).tolist() for k, v in s["layer"].items()})
def other(name, get, versions=V):
    e = {(i, v, k): dist(get(s, v)[1], ref(s, k)[1]) for i, s in enumerate(R) for v in versions for k in REF}
    print(name, "E against T1:")
    for i, s in enumerate(R):
        print("  ", s["star"], {v: round(e[i, v, "T1"], 2) for v in versions}, "L over T1:", {v: np.round(get(s, v)[1] / ref(s, "T1")[1], 2).tolist() for v in versions})
    for k in REF:
        rule("K6", "L3", k, e, "   ")
other("way out ended at 1e10", lambda s, v: A(s["end_1e10"][v]) if v != "K6" else lk(s, v))
other("nearest axis", lambda s, v: A(s["axes"][v]))
for h in ("0.3", "0.15", "0.075"):
    other(f"cells of {h}", lambda s, v: A(s["cells"][h][v]))
