#!/usr/bin/env python3
"""The blind cosmology runs against Fig. 4 of Ning et al. 2026 (arXiv:2612.13329): PLAN.md, committed before the runs.

    judge.py FOLDER            the verdict, once: from the two judged runs alone; written to FOLDER/judgement.json
    judge.py FOLDER --report   afterwards: the two runs that are reported and never judged, and what PLAN.md says they mean

Needs numpy, h5py and Python 3.11. Tests: python3 -m unittest test_judge.py."""
import csv, json, math, os, re, sys, tomllib

HERE = os.path.dirname(os.path.abspath(__file__)); SECOND = HERE + "/../scalar-induced-gw/reference/second_order_n256.csv"
PROGRAM, K_STAR, END = "71238d3d", 20.0, 40 * math.pi
JUDGED = {"sigw_n256_a1e-2": 1e-2, "sigw_n256_a4e-3": 4e-3}
CRITERIA = [("sigw_n256_a1e-2", "R_p", 0.54, 0.075), ("sigw_n256_a1e-2", "R_E", 0.84, 0.07), ("sigw_n256_a4e-3", "R_p", 0.6624, 0.075)]
KNOWN = {1e-6: (0.9844, 1.0333), 1e-3: (0.8571, 0.9334)}      # (R_p, R_E) of the runs of 20 December, seed 1, N = 256

class Refused(Exception): pass

def rows(path):
    with open(path) as f: return list(csv.DictReader(l for l in f if not l.startswith("#")))

def second_order(path):
    """{k/k*: Omega/A^2} at k* tau = 40 pi."""
    s = {float(r["k_over_kstar"]): float(r["omega_over_a2"]) for r in rows(path) if float(r["epoch_pi"]) == 40}
    if len([k for k in s if k <= 3 + 1e-9]) != 60: raise Refused(f"{path}: not a complete second-order spectrum")
    return s

def figure(): return {float(r["a_zeta"]): (float(r["R_p"]), float(r["R_E"])) for r in rows(HERE + "/reference/fig_4.csv")}

def peak(s): return max(w for k, w in s.items() if k < 3 - 1e-9)                                  # Eq. 6: over k/k* < 3

def energy(s):                                                                                   # Eq. 7 to 3 k*, trapezoid in ln k
    p = sorted((k, w) for k, w in s.items() if k <= 3 + 1e-9); return sum(0.5 * (a[1] + b[1]) * math.log(b[0] / a[0]) for a, b in zip(p, p[1:]))

def ratios(s, so): return peak(s) / peak(so), energy(s) / energy(so)

def spectrum(attrs, name, amplitude, t, k, omega):
    """The last spectrum of a run as {k/k*: Omega/A^2}, or None where the run failed: (spectrum, words)."""
    result = attrs.get("result", "")
    if not re.match("completed|failed|stopped", result): raise Refused(f"{name}: the run is not at its end (result: {result!r}); ask the Author")
    if not attrs.get("git_commit", "").startswith(PROGRAM): raise Refused(f"{name}: made by git {attrs.get('git_commit')!r}, not {PROGRAM}")
    if attrs.get("resumed_by"): raise Refused(f"{name}: resumed")
    with open(f"{HERE}/runs/{name}.toml", "rb") as f: mine = tomllib.load(f)
    if tomllib.loads(attrs["run_file"]) != mine: raise Refused(f"{name}: not the committed run file")
    if not result.startswith("completed"): return None, result
    if t is None or abs(K_STAR * t / END - 1) > 1e-6: return None, f"{result}, but no spectrum at k* tau = 40 pi"
    s = {round(q / K_STAR, 9): w / amplitude**2 for q, w in zip(k, omega) if q <= 3 * K_STAR + 1e-6}
    if len(s) != 60 or not all(math.isfinite(w) and w >= 0 for w in s.values()): return None, f"{result}, but the spectrum has values that are not finite"
    return s, result

def read(folder, name, amplitude):
    path = os.path.join(folder, name + ".h5")
    if not os.path.exists(path): raise Refused(f"{path} is missing: no verdict without both runs; ask the Author if a run ended without an output")
    import h5py
    with h5py.File(path, "r") as f:
        attrs = {k: v.decode() if isinstance(v, bytes) else str(v) for k, v in f.attrs.items()}
        g = f.get("gw_spectrum"); n = 0 if g is None else len(g["t"])
        if not n or "gw_spectrum_k" not in f: return (*spectrum(attrs, name, amplitude, None, [], []), attrs)
        bins = range(1, sum(c.startswith("omega_") for c in g) + 1)
        return (*spectrum(attrs, name, amplitude, float(g["t"][-1]), [float(f["gw_spectrum_k"][f"k_{b}"][0]) for b in bins], [float(g[f"omega_{b}"][-1]) for b in bins]), attrs)

def verdict(spectra, so):
    """The rows of the table and whether all are met. spectra: {name: spectrum or None}."""
    out = [dict(run=n, what="reaches k* tau = 40 pi with finite values", met=spectra[n] is not None) for n in JUDGED]
    for n, what, target, allowed in CRITERIA:
        if spectra[n] is None: out.append(dict(run=n, what=what, target=target, met=False)); continue
        v = ratios(spectra[n], so)[what == "R_E"]; d = v / target - 1
        out.append(dict(run=n, what=what, value=v, target=target, difference=d, allowed=allowed, met=abs(d) <= allowed))
    return out, all(r["met"] for r in out)

def grid(fine, coarse, paper):
    """What the pair N = 192 and 256 says of the gap to Fig. 4 (PLAN.md, 'Two runs that are reported'), for one ratio."""
    change, gap = fine - coarse, paper - fine
    if abs(change) < 0.005: return change, gap, None, "CANNOT TELL" if abs(gap) < 0.005 else "THE GRID DOES NOT EXPLAIN THE GAP"
    q = gap / change
    return change, gap, q, "THE GRID CAN EXPLAIN THE GAP" if 0.43 <= q <= 1.5 else "CANNOT TELL" if 0 <= q < 0.43 else "THE GRID DOES NOT EXPLAIN THE GAP"

def growth(gaps):
    """gaps in per cent at 1e-3, 2e-3, 4e-3, 1e-2."""
    d = gaps[-1] - gaps[0]
    if abs(d) < 2: return "CANNOT TELL"
    return "GROWS STEADILY" if all((b - a) * math.copysign(1, d) >= -0.5 for a, b in zip(gaps, gaps[1:])) else "DOES NOT GROW STEADILY"

def judge(folder):
    target = os.path.join(folder, "judgement.json")
    if os.path.exists(target): raise Refused(f"judged already: {target}")
    so, spectra, about = second_order(SECOND), {}, {}
    for n, a in JUDGED.items(): spectra[n], words, attrs = read(folder, n, a); about[n] = dict(result=words, git=attrs["git_commit"], background_error=attrs.get("background_error"))
    out, passed = verdict(spectra, so)
    values = {n: s and ratios(s, so) for n, s in spectra.items()}
    with open(target, "x") as f: json.dump(dict(passed=passed, rows=out, runs=about, ratios=values, spectra=spectra), f, indent=1)
    for r in out: print("met   " if r["met"] else "MISSED", r["run"], r["what"], f"{r['value']:.4f}, wanted {r['target']} within {100 * r['allowed']:g} %: {100 * r['difference']:+.1f} %" if "value" in r else "")
    if values["sigw_n256_a4e-3"]: print(f"reported only: R_E at 4e-3 is {values['sigw_n256_a4e-3'][1]:.4f}, Fig. 4 {figure()[4e-3][1]:.4f}")
    print("VERDICT:", "PASSED" if passed else "MISSED")

def report(folder):
    path = os.path.join(folder, "judgement.json")
    if not os.path.exists(path): raise Refused("the verdict comes first: judge.py FOLDER")
    with open(path) as f: j = json.load(f)
    print("These two runs were reported and never judged; the verdict stays", "PASSED" if j["passed"] else "MISSED")
    fig, mine = figure(), {JUDGED[n]: v for n, v in j["ratios"].items()} | KNOWN
    def one(name, a, reference):
        try:
            s, words, _ = read(folder, name, a)
            if s is None: print(f"{name}: {words}")
            return s and ratios(s, second_order(reference))
        except (Refused, FileNotFoundError) as e: print("not available:", e)
    coarse = one("sigw_n192_a1e-2", 1e-2, os.path.join(folder, "second_order_n192.csv")); mine[2e-3] = one("sigw_n256_a2e-3", 2e-3, SECOND)
    for i, what in enumerate(("R_p", "R_E")):
        if coarse and mine[1e-2]:
            d, g, q, words = grid(mine[1e-2][i], coarse[i], fig[1e-2][i])
            print(f"{what} at 1e-2: {coarse[i]:.4f} at N = 192, {mine[1e-2][i]:.4f} at 256, Fig. 4 {fig[1e-2][i]:.4f}; change {d:+.4f}, gap {g:+.4f}, gap / change {'-' if q is None else format(q, '.2f')}: {words}")
        else: print(f"{what} at 1e-2: a run is missing or did not reach the end: CANNOT TELL")
        gaps = {a: 100 * (mine[a][i] / fig[a][i] - 1) for a in sorted(mine) if mine[a]}
        print(f"{what}, gap to Fig. 4:", ", ".join(f"{a:g}: {g:+.1f} %" for a, g in gaps.items()), "->", growth([gaps[a] for a in (1e-3, 2e-3, 4e-3, 1e-2)]) if len(gaps) == 5 else "CANNOT TELL")

if __name__ == "__main__":
    if len(sys.argv) not in (2, 3) or sys.argv[2:] not in ([], ["--report"]): sys.exit(__doc__)
    try: (report if sys.argv[2:] else judge)(sys.argv[1])
    except Refused as e: print("REFUSED:", e); sys.exit(2)
