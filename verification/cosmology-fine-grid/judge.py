#!/usr/bin/env python3
"""The cosmology run with 512 points a side against Ning et al. 2026 (arXiv:2612.13329): PLAN.md, committed before the runs.

    judge.py FOLDER            the verdict, once, from sigw_n512_a1e-2.h5 alone; written to FOLDER/judgement.json
    judge.py FOLDER --report   afterwards: the run with 384 points, which is never judged

FOLDER holds the outputs and COMMIT (the program's commit, written by the script that ran them). Needs h5py. Tests: python3 -m unittest test_judge.py."""
import importlib.util, json, math, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
_s = importlib.util.spec_from_file_location("blind_judge", HERE + "/../blind-cosmology/judge.py"); blind = importlib.util.module_from_spec(_s); _s.loader.exec_module(blind)
Refused = blind.Refused
JUDGED, REPORTED, AMPLITUDE = "sigw_n512_a1e-2", "sigw_n384_a1e-2", 1e-2
CRITERIA = [("R_p", 0.54, 0.075), ("R_E", 0.84, 0.07)]
with open(HERE + "/../blind-cosmology/judgement.json") as f: AT_256 = json.load(f)["ratios"]["sigw_n256_a1e-2"]

def read(folder, name):
    with open(os.path.join(folder, "COMMIT")) as f: blind.PROGRAM = f.read().strip()
    if len(blind.PROGRAM) < 8: raise Refused("COMMIT: no commit")
    here, blind.HERE = blind.HERE, HERE          # (the run files are looked for beside this file)
    try: return blind.read(folder, name, AMPLITUDE)
    finally: blind.HERE = here

def verdict(ratios):
    """The rows and whether all are met; ratios: (R_p, R_E), or None where the run failed."""
    rows = [dict(what="reaches k* tau = 40 pi with finite values", met=ratios is not None)]
    for (what, target, allowed), v in zip(CRITERIA, ratios or (None, None)):
        rows.append(dict(what=what, target=target, allowed=allowed, value=v, met=v is not None and abs(v / target - 1) <= allowed))
    return rows, all(r["met"] for r in rows)

def order(coarse, middle, fine):
    """p of an error c h^p, from 256, 384 and 512 points; None if the changes have not the same sign or no p from 0.1 to 12 fits."""
    a, b = middle - coarse, fine - middle
    if a * b <= 0: return None
    f = lambda p: (256**-p - 384**-p) / (384**-p - 512**-p) - a / b
    lo, hi = 0.1, 12.0
    if f(lo) * f(hi) > 0: return None
    for _ in range(80):
        m = 0.5 * (lo + hi); lo, hi = (m, hi) if f(lo) * f(m) > 0 else (lo, m)
    return lo

def judge(folder):
    target = os.path.join(folder, "judgement.json")
    if os.path.exists(target): raise Refused(f"judged already: {target}")
    s, words, attrs = read(folder, JUDGED)
    ratios = s and blind.ratios(s, blind.second_order(blind.SECOND)); rows, passed = verdict(ratios)
    with open(target, "x") as f: json.dump(dict(passed=passed, rows=rows, ratios=ratios, result=words, git=attrs["git_commit"], background_error=attrs.get("background_error"), spectrum=s), f, indent=1)
    for r in rows: print("met   " if r["met"] else "MISSED", r["what"], f"{r['value']:.4f}, wanted {r['target']} within {100 * r['allowed']:g} %: {100 * (r['value'] / r['target'] - 1):+.1f} %" if r.get("value") is not None else "")
    print("VERDICT:", "PASSED" if passed else "MISSED")

def report(folder):
    path = os.path.join(folder, "judgement.json")
    if not os.path.exists(path): raise Refused("the verdict comes first: judge.py FOLDER")
    with open(path) as f: j = json.load(f)
    print("This run is reported and never judged; the verdict stays", "PASSED" if j["passed"] else "MISSED")
    s, words, _ = read(folder, REPORTED)
    if s is None or j["ratios"] is None: print("CANNOT TELL: a run did not reach the end:", words); return
    mine = blind.ratios(s, blind.second_order(blind.SECOND))
    for (what, target, allowed), a, b, c in zip(CRITERIA, AT_256, mine, j["ratios"]):
        p = order(a, b, c)
        print(f"{what}: {a:.4f} at N = 256, {b:.4f} at 384, {c:.4f} at 512; paper {target}; last change {c - b:+.4f}: {'SETTLED' if abs(c - b) < allowed * target else 'NOT SETTLED'};",
              "no order of convergence" if p is None else f"order {p:.1f}, extrapolated {c + (c - b) / ((512 / 384)**p - 1):.4f}")

if __name__ == "__main__":
    if len(sys.argv) not in (2, 3) or sys.argv[2:] not in ([], ["--report"]): sys.exit(__doc__)
    try: (report if sys.argv[2:] else judge)(sys.argv[1])
    except Refused as e: print("REFUSED:", e); sys.exit(2)
