#!/usr/bin/env python3
"""The tables and the criteria C8 and P1 to P4 of PLAN_0.18.md from results_0.18/. Written before the runs were looked at."""
import math, pathlib, re

HERE = pathlib.Path(__file__).parent
NEW, OLD = HERE / "results_0.18", HERE / "0.16" / "results"
WAYS = ["mean", "fourth_order"]


def says(ok):
    return "met" if ok else "MISSED"


def static(folder, name, ways):
    out = {}
    for line in (folder / f"{name}.txt").read_text().splitlines():
        m = re.match(r"\s*(.+?)\s{1,}(mc|wenoz|-)\s+(\S+)\s+(\S+) (\S+) (\S+)", line)
        if m and m[3] in ways:
            out[m[1], m[2], ways.index(m[3])] = [m[4], m[5], m[6]]
    return out


def lines(word):
    """The runs' last lines: their words before the first number, then their numbers by name."""
    out = {}
    for f in sorted(NEW.glob("*.txt")):
        for line in f.read_text().splitlines():
            w = line.replace("(", " ").replace(")", " ").split()
            if w and w[0] == word:
                n = next(i for i, x in enumerate(w) if re.match(r"[-+]?[\d.]", x))
                v = {}
                for a, b in zip(w[n + 1:], w[n + 2:]):
                    if not re.match(r"[-+]?[\d.]", a):
                        try:
                            v[a] = float(b)
                        except ValueError:
                            pass
                out[tuple(w[1:n]) + (float(w[n]),)] = v
    return out


def ratio(a, b):
    return abs(a) / abs(b) if b else (0.0 if a == 0 else math.inf)


def p1():
    print("## P1: the numbers of 0.16")
    for name in ("force", "rates", "stress"):
        if not (NEW / f"{name}.txt").exists():
            continue
        new, old = static(NEW, name, WAYS), static(OLD, name, ["mean", "from_points"])
        same = [new[k] == old[k] for k in new]
        print(f"{name}: {sum(same)} of {len(same)} rows digit for digit: {says(all(same) and len(same) > 0)}")
        for k in new:
            if new[k] != old[k]:
                print("  ", k, new[k], old[k])
    if (NEW / "hole.txt").exists():
        read = lambda d: (d / "hole.txt").read_text().splitlines()[1:]
        print("hole:", says(read(NEW) == read(OLD)))
    r = lines("RESULT")
    for case in ("rest-fixed", "rest"):
        for way, was in zip(WAYS, ("mean", "from_points")):
            v = r.get((case, way, "wenoz", 1.0))
            if v is None:
                continue
            w = next(x for x in (OLD / f"{case}_wenoz_1.0_{was}.txt").read_text().splitlines() if x.startswith("RESULT")).split()
            o = {w[i]: float(w[i + 1]) for i in range(5, len(w) - 1, 2)}
            off = [abs(v[k] / o[k] - 1) for k in ("drift", "mass")]
            print(f"{case} {way}: drift {v['drift']:+.4e} (was {o['drift']:+.4e}), rest mass {v['mass']:+.4e} (was {o['mass']:+.4e}): {says(max(off) <= 0.02)}")


def p2():
    print("\n## P2: gas falling into a hole, exact solution")
    m = lines("MICHEL")
    for scheme in ("mc", "wenoz"):
        e = {w: [m.get((w, scheme, h)) for h in (0.5, 0.25, 0.125)] for w in WAYS}
        if any(x is None for v in e.values() for x in v):
            continue
        for w in WAYS:
            v = [x["error"] for x in e[w]]
            print(f"{scheme} {w}: " + " ".join(f"{x:.4e}" for x in v) + f", orders {math.log2(v[0] / v[1]):.2f} {math.log2(v[1] / v[2]):.2f}, resets {[int(x['resets']) for x in e[w]]}")
        r = [b["error"] / a["error"] for a, b in zip(*e.values())]
        print(f"  ratios {[round(x, 3) for x in r]}: {says(max(r) <= 1.05)}; no reset: {says(all(x['resets'] == 0 for x in e['fourth_order']))}")
        if scheme == "mc":
            v = [x["error"] for x in e["fourth_order"]]
            print(f"  order of the finer pair: {says(math.log2(v[1] / v[2]) >= 1.8)}")


def p3():
    print("\n## P3: gas around a puncture")
    p = lines("PUNCTURE")
    for (w, h), v in sorted(p.items(), key=lambda k: (-k[0][1], k[0][0])):
        print(f"{w} {h}: density at 1 {v['density_at_1']:.6e}, rest mass outside 0.5 {v['mass_outside_0.5']:.6e}, peak {v['peak']:.4e}, resets {int(v['resets'])}, strong field {int(v['strong'])}, faces zeroed {int(v['zeroed'])}")
    hs = sorted({k[1] for k in p}, reverse=True)
    for h in hs:
        a, b = p.get(("mean", h)), p.get(("fourth_order", h))
        if a and b:
            print(f"h {h}: resets at most today's: {says(all(b[k] <= a[k] for k in ('resets', 'strong')))}")
        for k in ("density_at_1", "mass_outside_0.5"):
            if all((w, x) in p for w in WAYS for x in (h, h / 2)):
                far = [abs(p[w, h][k] / p[w, h / 2][k] - 1) for w in WAYS]
                print(f"h {h} {k}: from half the spacing {far[0]:.4e} today, {far[1]:.4e}: ratio {ratio(far[1], far[0]):.3f}: {says(far[1] <= 1.05 * far[0])}")


def p4():
    print("\n## P4: the magnetised star at rest")
    r = lines("RESULT")
    for h in sorted({k[-1] for k in r if k[0] == "magnetised"}, reverse=True):
        a, b = (r.get(("magnetised", w, "wenoz", h)) for w in WAYS)
        if not (a and b):
            continue
        d, e = ratio(b["drift"], a["drift"]), ratio(b["E_mag"], a["E_mag"])
        print(f"h {h}: drift {a['drift']:+.4e} today, {b['drift']:+.4e}, ratio {d:.3f}: {says(d < 0.95)}")
        print(f"  magnetic energy {a['E_mag']:+.4e} today, {b['E_mag']:+.4e}, ratio {e:.3f}: {says(e <= 1.05)}")
        print(f"  div B {a['div_B']:.1e}, {b['div_B']:.1e}; resets {int(a['resets'])}, {int(b['resets'])}: {says(b['resets'] <= a['resets'])}; rest mass {a['mass']:+.3e}, {b['mass']:+.3e}; H {a['H']:.3e}, {b['H']:.3e}; M {a['M']:.3e}, {b['M']:.3e}")


def c8():
    f = NEW / "cost.txt"
    if f.exists():
        print("\n## C8: time per step on the processor")
        for line in f.read_text().splitlines():
            if line.startswith("COST"):
                x = float(line.split()[-1])
                print(line, "" if "fixed" in line else says(x <= 1.25))


for part in (p1, p2, p3, p4, c8):
    part()
