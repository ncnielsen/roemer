import sys, subprocess
sys.path.insert(0, "<SCRATCH>/areas/spacetime/py"); sys.path.insert(0, "<SCRATCH>/areas/spacetime/check")
import numpy as np
from jets import *
from phys import *
PROBE = "<TARGET>/release/probe-spacetime-1"
SP = Space(4)
NAMES = ["chi"] + ["gt%d%d" % s for s in S6] + ["Khat"] + ["At%d%d" % s for s in S6] + ["Theta"] + ["Gam%d" % i for i in R3] + ["alpha"] + ["beta%d" % i for i in R3]
GROUP = {"chi": [0], "gt": range(1, 7), "Khat": [7], "At": range(8, 14), "Theta": [14], "Gam": range(15, 18), "alpha": [18], "beta": range(19, 22)}

def fields(rng, on):
    """random smooth fields; `on` = set of switched-on parts among metric K Theta Z lapse shift matter"""
    zero = lambda: Jet.const(SP, 0.0)
    P = lambda c0, amp, key: rand_poly(SP, rng, c0, amp) if key in on else Jet.const(SP, c0)
    f = {}
    f["g"] = sym([P(1.3 if i == j else 0.0, 0.25, "metric") for i, j in S6])
    f["K"] = sym([P(0.0, 0.4, "K") for _ in S6])
    f["T"] = P(0.0, 0.3, "Theta")
    f["Z"] = [P(0.0, 0.3, "Z") for _ in R3]
    f["a"] = P(0.8, 0.25, "lapse")
    f["b"] = [P(0.0, 0.3, "shift") for _ in R3]
    f["rho"] = P(0.0, 0.05, "matter")
    f["Si"] = [P(0.0, 0.05, "matter") for _ in R3]
    f["Sij"] = sym([P(0.0, 0.05, "matter") for _ in S6])
    return f

def record(u, f, q, head):
    v = [x.x for x in u]
    d1 = lambda x: [x.D(k).x for k in R3]
    d2 = lambda x: [x.D(k).D(l).x for k in R3 for l in R3]
    v += d1(u[0]) + d2(u[0])
    for k in R3: v += [u[1 + c].D(k).x for c in range(6)]
    for k in R3:
        for l in R3: v += [u[1 + c].D(k).D(l).x for c in range(6)]
    v += d1(u[7]) + d1(u[14])
    for j in R3: v += [u[15 + i].D(j).x for i in R3]
    v += d1(u[18]) + d2(u[18])
    for j in R3: v += [u[19 + i].D(j).x for i in R3]
    for j in R3:
        for k in R3: v += [u[19 + i].D(j).D(k).x for i in R3]
    v += [sum(u[19 + k].x * u[m].D(k).x for k in R3) for m in range(22)]
    v += [f["rho"].x] + [s.x for s in f["Si"]] + [f["Sij"][i][j].x for i, j in S6] + [q.S.x]
    return head + " " + " ".join("%.17e" % x for x in v)

def run_probe(lines, probe=PROBE, tag=""):
    path = "<SCRATCH>/areas/spacetime/check/cases%s.txt" % tag
    open(path, "w").write("\n".join(lines) + "\n")
    out = subprocess.run([probe, path], capture_output=True, text=True, check=True).stdout
    return np.array([[float(x) for x in l.split()] for l in out.strip().split("\n")])

def scale(v):  # size of each group of fields in the reference
    return {g: max(1e-3, max(abs(v[i]) for i in ix)) for g, ix in GROUP.items()}

ALL = {"metric", "K", "Theta", "Z", "lapse", "shift", "matter"}
if __name__ == "__main__":
    lines, refs, tags = [], [], []
    sets = [("all on", ALL)] + [("only " + k, {k}) for k in sorted(ALL)] + [("metric+" + k, {"metric", k}) for k in sorted(ALL - {"metric"})] + [("all but " + k, ALL - {k}) for k in sorted(ALL)]
    nseed = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    for name, on in sets:
        for seed in range(nseed):
            rng = np.random.default_rng(1000 + seed)
            f = fields(rng, on); q = geometry(f); u = conformal_state(f, q)
            fb = dict(f); fb["T"] = Jet.const(SP, 0.0); ub = conformal_state(fb, q)
            al = f["a"].x
            for form, kind, rg in [("ccz4", "ccz4", "evolved"), ("z4cc", "ccz4", "evolved"), ("z4c", "z4c", "evolved"), ("z4c", "z4c", "from-metric"), ("bssn", "bssn", "from-metric"), ("bssn", "bssn", "evolved")]:
                for lapse, shift, eta, coef in [("1+log", "gamma", 2.0, 0.75), ("1+log", "gamma", 1.3, 1.0), ("harmonic", "harmonic", 2.0, 0.75), ("frozen", "frozen", 2.0, 0.75)]:
                    for k1, k2, div in [(0.0, 0.0, 0), (0.37, 0.0, 0), (0.37, -0.6, 0), (0.37, 0.45, 1)]:
                        head = f"{form} {lapse} {shift} {eta} {coef} {k1} {k2} {div} {rg}"
                        ff, uu = (fb, ub) if form == "bssn" else (f, u)
                        ref = rates(ff, q, kind, k1 / al if div else k1, k2, lapse, shift, eta, coef, "published" if rg == "from-metric" else "evolved")
                        lines.append(record(uu, ff, q, head)); refs.append([x.x for x in ref]); tags.append((name, form, rg, lapse, (k1, k2, div)))
    out = run_probe(lines)
    refs = np.array(refs)
    worst = {}
    for t, o, r in zip(tags, out, refs):
        sc = scale(r)
        for g, ix in GROUP.items():
            e = max(abs(o[i] - r[i]) for i in ix) / sc[g]
            k = (t[1], t[2], g)
            if e > worst.get(k, (0,))[0]: worst[k] = (e, t)
    print("cases", len(lines), "largest difference relative to the size of the group of rates")
    for form, rg in [("ccz4", "evolved"), ("z4cc", "evolved"), ("z4c", "evolved"), ("z4c", "from-metric"), ("bssn", "from-metric"), ("bssn", "evolved")]:
        print("%-5s %-12s" % (form, rg), " ".join("%s %.1e" % (g, worst.get((form, rg, g), (0,))[0]) for g in GROUP))
    np.save("<SCRATCH>/areas/spacetime/check/last.npy", np.array([out, refs]))
