#!/usr/bin/env python3
"""The blind proof of PLAN_BLIND.md: python3 blind.py PROGRAM FOLDER [--trial]     PROGRAM = target/release/examples/trace_state

The draws come from the operating system and go to a file whose content is not shown. The pairs of runs are shuffled and numbered; what the tracer
gets has no settings in it. Only when all its answers are written are the draws opened and the answers judged.
--trial uses the runs of PLAN.md, whose answers are known already: it tries this script, not the tracer."""
import glob
import hashlib
import json
import math
import os
import random
import shutil
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
TERMS = ["dissipation", "damping", "advection", "lapse_derivatives", "shift_derivatives", "gradient_K", "metric_second", "metric_first", "no_derivatives"]
STEADY = ["lapse_derivatives", "shift_derivatives", "gradient_K", "metric_second", "metric_first", "no_derivatives"]
FIELDS = ["chi", "gt_xx", "gt_xy", "gt_xz", "gt_yy", "gt_yz", "gt_zz", "K_hat", "At_xx", "At_xy", "At_xz", "At_yy", "At_yz", "At_zz", "Theta", "Gamt_x", "Gamt_y", "Gamt_z",
          "alpha", "beta_x", "beta_y", "beta_z"]
KIND = np.array([0] * 7 + [1] * 11 + [2] * 4)            # metric, curvature, gauge
LEVELS = (1e-10, 1e-8, 1e-6, 1e-4)


def draw(rng, trial):
    log = lambda lo, hi: 10 ** rng.uniform(math.log10(lo), math.log10(hi))
    out = []

    def wave():
        w = {"case": "wave", "points": 20, "length": 1.0, "eps": 0.02, "shifted": 0, "words": ["case=wave"]}
        if not trial:
            n, a, l, s = rng.randint(30, 60), log(0.03, 0.15), log(0.5, 3), rng.randint(0, 1)
            w = {"case": "wave2", "points": n, "length": l, "eps": 0.03, "shifted": s, "words": ["case=wave2", f"amplitude={a!r}", f"wavelength={l!r}", f"points={n}", f"shifted={s}"]}
        w["dt"] = 0.25 * w["length"] / w["points"]
        w["steps"], w["every"] = 8 * w["points"], 1
        return w

    def box():
        w = {"case": "box", "points": 29, "dt": 0.125, "words": ["case=box"]}
        if not trial:
            h, a, b = log(0.3, 1), log(0.005, 0.03), rng.uniform(3, 5)
            w = {"case": "box2", "points": 29, "dt": 0.25 * h, "words": ["case=box2", f"amplitude={a!r}", f"width={b * h!r}", f"spacing={h!r}"]}
        return {**w, "eps": 0.03, "steps": 48, "every": 2}

    def add(kind, run, **more):
        out.append({"kind": kind, **run, "look": rng.randint(run["steps"] // 4, run["steps"]) // run["every"] * run["every"], **more})

    def spike(run, lo):
        return dict(at=rng.randint(run["steps"] // 8, run["steps"] - 20), point=rng.randrange(run["points"]), field=rng.randrange(22), size=rng.choice([-1, 1]) * log(lo, 1e-4))

    add("none", wave())
    add("noise", wave(), noise=3e-15)
    for _ in range(5):
        add("a", wave(), term="dissipation", factor=log(0.1, 1))
    for term in TERMS:
        add("b1", wave(), term=term, factor=log(1e-4, 1e-2))
    for _ in range(5):
        add("b2", wave(), term=rng.choice(STEADY), factor=log(1e-7, 1e-5))
    for _ in range(2):
        add("c", box(), rate=log(1e-7, 1e-5))
    for _ in range(5):
        w = wave()
        add("d", w, **spike(w, 1e-7))
    for _ in range(3):
        w = wave()
        add("e", w, term="dissipation", factor=log(0.1, 1), **spike(w, 1e-5))
    rng.shuffle(out)
    return out


def numbers(path):
    """The values of a state file, without the tracer's code."""
    raw = open(path, "rb").read()
    _, n, rest = raw.split(b"\n", 2)
    return np.frombuffer(rest[int(n):], dtype="<f8").reshape(-1, 22)


def bare(folder):
    """Take the settings out of the headers."""
    for p in glob.glob(folder + "/*.state"):
        first, n, rest = open(p, "rb").read().split(b"\n", 2)
        head, body = rest[:int(n)], rest[int(n):]
        a = head.index(b"[settings]\n")
        b = head.find(b"[ledger]\n", a)
        head = head[:a] + (head[b:] if b >= 0 else b"")
        with open(p, "wb") as f:
            f.write(first + b"\n%d\n" % len(head) + head + body)


def answer(program, folder, pairs):
    env = {**os.environ, "CUDA_VISIBLE_DEVICES": "", "HIP_VISIBLE_DEVICES": "", "RAYON_NUM_THREADS": "4", "OPENBLAS_NUM_THREADS": "2"}
    f = lambda name: os.path.join(folder, name)

    def run(*words):
        subprocess.run(["nice", "-n", "19", program, *words], check=True, env=env, stdout=subprocess.DEVNULL)

    def tracer(name, *words):
        subprocess.run([sys.executable, "-I", os.path.join(HERE, "tracer.py"), *words, "--json", f(name + ".json")], check=True, env=env, stdout=open(f(name + ".txt"), "w"))
        return json.load(open(f(name + ".json")))

    answers, truths = {}, {}
    for i, q in enumerate(pairs):
        name = f"pair_{i + 1:02}"
        a, b, ra, rb, tenth = (f(x) for x in ("A", "B", "rates_A", "rates_B", "tenth"))
        for x in (a, b, ra, rb, tenth):
            shutil.rmtree(x, ignore_errors=True)
        evolve = lambda to, *words: run("evolve", to, *q["words"], f"t_end={q['steps'] * q['dt']!r}", f"every={q['every']}", *words)
        evolve(a)
        states = sorted(glob.glob(a + "/*.state"))
        largest = np.max([np.abs(numbers(p)).max(0) for p in states], axis=0)
        size = np.array([largest[KIND == k].max() for k in KIND])
        steady = (lambda x: [f"dissipation={q['eps'] * (1 + x)!r}"]) if q.get("term") == "dissipation" else (lambda x: [f"plant=term:{q['term']}:{x!r}"])
        words = steady(q["factor"]) if "term" in q else []
        change = [f"plant=value:{q['at']}:{q['point']}:{FIELDS[q['field']]}:{float(q['size'] * size[q['field']])!r}"] if "at" in q else []
        if q["kind"] == "c":
            words = [f"plant=edge:{q['rate']!r}"]
        look = f"{a}/{q['look']:06}.state"
        run("rates", look, ra)
        run("rates", look, rb, *words)
        if q["kind"] != "b1":
            evolve(b, *words, *change, *([f"noise={q['noise']}"] if "noise" in q else []))
        if q["kind"] in ("a", "b2"):                     # the time, without the tracer: a tenth of the plant passes a tenth of each level
            evolve(tenth, *steady(q["factor"] / 10))
            worst = [float((np.abs(numbers(p.replace(a, tenth)) - numbers(p)) / size).max()) for p in states]
            truths[name] = {f"{v:.0e}": next((k * q["dt"] * q["every"] for k, w in enumerate(worst) if w >= v / 10), None) for v in LEVELS}
        for x in (a, b, ra, rb):
            bare(x)
        answers[name] = {"rates": tracer(name + "_rates", "rates", ra, rb + "/rates.state")}
        if q["kind"] != "b1":
            answers[name]["states"] = tracer(name + "_states", "states", a, b)
        for x in (a, b, ra, rb, tenth):
            shutil.rmtree(x, ignore_errors=True)
    return answers, truths


def judge(q, r, truth):
    out = []
    say = lambda what, ok, text: out.append([what, bool(ok), str(text)])
    part, s = r["rates"], r.get("states")
    if q["kind"] in ("a", "b1", "b2", "e"):
        say("part", part["term"] == q["term"] and abs(part.get("factor", 0) / q["factor"] - 1) < 0.01, f"{part['term']} x {part.get('factor', float('nan')):.5g} (planted {q['term']} x {q['factor']:.5g})")
    elif q["kind"] == "c":
        say("part", part["term"] == "outer_boundary", part["verdict"])
    else:
        say("part", part["term"] is None and part["verdict"].startswith("the rates are the same"), part["verdict"])
    if s is None:
        return out
    silent = s["levels"] == [] and s["place"] is None and s["shape"] is None
    shape = s["shape"] or {"shape": None}
    # a source that is there from the start gives t; the derivatives of a shift that is zero at the start grow like t, so their source gives t^2
    due = 2 if q.get("term") == "shift_derivatives" and not q["shifted"] else 1
    power = lambda: say("shape", shape["shape"] == "power of time" and abs(shape["leading_power"] - due) <= 0.25, f"{shape['shape']}, leading power {shape.get('leading_power', float('nan')):.2f} (due {due})")
    if q["kind"] == "none":
        say("the same", s["identical"] and silent, s["identical"])
    if q["kind"] == "noise":
        say("nothing named", not s["identical"] and silent, f"largest {s['largest']:.1e}")
    if q["kind"] in ("a", "b2"):
        found = {f"{v['level']:.0e}": v["t"] for v in s["levels"]}
        step = q["dt"] * q["every"] * (1 + 1e-6)
        ok = all((k in found) == (t is not None) and (t is None or abs(found[k] - t) <= step) for k, t in truth.items())
        say("time", ok, "; ".join(f"{k}: {found.get(k, math.nan):.5g} and {t or math.nan:.5g}" for k, t in truth.items() if k in found or t is not None) or "no level is passed, and none named")
        if any(t is not None for t in truth.values()):
            say("place", s["place"] == "spread over the grid", s["place"])
            power()
    if q["kind"] == "c":
        first = s["levels"][0] if s["levels"] else {"t": math.nan, "after": math.nan}
        say("time", first["after"] == 0 and abs(first["t"] - q["dt"] * q["every"]) < 1e-9, first["t"])
        say("place", s["place"] == "the outer edge", s["place"])
        say("shape", shape["shape"] == "inward from the edge" and 0.85 <= shape["speed"] <= 1.15, f"{shape['shape']}, speed {shape.get('speed', float('nan')):.3f}")
    if q["kind"] == "d":
        say("shape", shape["shape"] == "jump", shape["shape"])
    if q["kind"] == "e":
        power()
    if q["kind"] in ("d", "e"):
        j = s["jumps"][0] if s["jumps"] else None
        if j is None:
            say("jump", False, "none found")
        else:
            say("time", abs(j["after"] - (q["at"] - 1) * q["dt"]) < 1e-9 and abs(j["until"] - q["at"] * q["dt"]) < 1e-9, f"{j['after']:.5g} to {j['until']:.5g} (planted at {q['at'] * q['dt']:.5g})")
            say("point", j["point"]["index"] == [q["point"], 0, 0] and j["place"] == "one point", f"{j['point']['index'][0]}, {j['place']} (planted {q['point']})")
            say("field", j["field"] == FIELDS[q["field"]], f"{j['field']} (planted {FIELDS[q['field']]})")
            say("size", abs(j["size"] / q["size"] - 1) < 0.01, f"{j['size']:.4g} (planted {q['size']:.4g})")
    return out


def main(program, folder, trial):
    if os.path.exists(folder):
        sys.exit(f"{folder} is there already: one proof, one folder")
    os.makedirs(folder)
    commit = subprocess.run(["git", "-C", HERE, "status", "--porcelain", "--", HERE, os.path.join(HERE, "../../../solver")], capture_output=True, text=True).stdout
    if commit and not trial:
        sys.exit("refused: something here is not committed\n" + commit)
    digest = lambda p: hashlib.sha256(open(p, "rb").read()).hexdigest()
    sealed, given = os.path.join(folder, "draws.json"), os.path.join(folder, "answers.json")
    with open(sealed, "w") as f:
        json.dump(draw(random.Random(1) if trial else random.SystemRandom(), trial), f, indent=1)
    print("draws sealed  ", digest(sealed), flush=True)
    answers, truths = answer(program, folder, json.load(open(sealed)))
    with open(given, "w") as f:
        json.dump(answers, f, indent=1)
    print("answers sealed", digest(given), flush=True)

    results = []
    for i, q in enumerate(json.load(open(sealed))):
        name = f"pair_{i + 1:02}"
        checks = judge(q, answers[name], truths.get(name))
        results.append({"pair": name, "kind": q["kind"], "met": all(c[1] for c in checks), "checks": checks})
    results.sort(key=lambda r: (r["kind"] not in ("none", "noise"), r["kind"], r["pair"]))
    for r in results:
        print(f"{r['kind']:5} {r['pair']} {'met   ' if r['met'] else 'MISSED'} " + "; ".join(f"{'' if c[1] else 'MISSED '}{c[0]}: {c[2]}" for c in r["checks"]))
    missed = [f"{r['kind']} ({r['pair']})" for r in results if not r["met"]]
    verdict = f"{len(results) - len(missed)} of {len(results)} pairs met: " + ("PASSED" if not missed else "NOT PASSED, missed " + ", ".join(missed))
    if trial:
        verdict = "a trial of the script, not the proof. " + verdict
    print(verdict)
    with open(os.path.join(folder, "blind.json"), "w") as f:
        json.dump({"verdict": verdict, "draws_sha256": digest(sealed), "answers_sha256": digest(given), "draws": json.load(open(sealed)), "times_without_the_tracer": truths, "results": results}, f, indent=1)


if __name__ == "__main__":
    a = [x for x in sys.argv[1:] if x != "--trial"]
    if len(a) != 2:
        sys.exit(__doc__)
    main(*a, "--trial" in sys.argv)
