#!/usr/bin/env python3
"""name_parts.py on plants of our own: python3 try_parts.py PROGRAM FOLDER [--trial SEED [--first N]] [--jobs N]

The "other code" is Roemer made different: Z4c without damping in the place of BSSN (its Theta is thrown away), the second derivatives of the metric
1e-5 stronger, the trace of At taken out after every step. The draws come from the operating system and are opened when all answers are written;
--trial takes pairs, triples and unlisted methods in time from a seed and is no proof."""
import concurrent.futures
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

import name_parts as np_
import read_einstein_toolkit as et
import tracer as tr

HERE = os.path.dirname(os.path.abspath(__file__))
PARTS, FORMS = list(np_.PARTS), list(np_.FORMS)
GAP = ["term_metric_second", 1e-5]


def unlisted(rng, order):
    """A table that is not in the tool's list: order 3 with three stages, from two nodes (the four conditions for order 3 give the rest); order 2 with two, from one."""
    if order == 2:
        a = rng.choice([rng.uniform(0.35, 0.45), rng.uniform(0.75, 0.9), rng.uniform(1.1, 1.3)])
        return [[a], [1 - 1 / (2 * a), 1 / (2 * a)]]
    while True:
        c, d = rng.uniform(0.2, 1), rng.uniform(0.2, 1)
        if abs(c - d) < 0.1 or abs(2 - 3 * c) < 0.1:
            continue
        v, w = (3 * d - 2) / (6 * c * (d - c)), (2 - 3 * c) / (6 * d * (d - c))
        a = 1 / (6 * w * c)
        if max(abs(v), abs(w), abs(a)) < 3:
            return [[c], [d - a, a], [1 - v - w, v, w]]


def draw(rng):
    size = lambda lo, hi: rng.choice([-1, 1]) * 10 ** rng.uniform(math.log10(lo), math.log10(hi))
    x = lambda n: 1.0 if n in FORMS else rng.uniform(1, 5) if n == "dissipation" and rng.random() < 0.5 else size(0.05, 0.9)
    out = [{"kind": "nothing", "how": h} for h in ("the same run", "a setting that does nothing", "rounding at the start", "rounding at the start")]
    out += [{"kind": "one", "parts": {n: x(n)}} for n in PARTS + FORMS]
    out += [{"kind": "one", "parts": {f"rk{p} other": unlisted(rng, p)}} for p in (3, 3, 3, 3, 2)]
    out += [{"kind": "one", "parts": {"rk2 other": [[0.5], [0, 0.5], [0, 0, 1]]}}]               # order 2 with three stages: the midpoint once more
    pairs = [(a, b) for i, a in enumerate(PARTS) for b in PARTS[i + 1:]]
    out += [{"kind": "two", "parts": {n: x(n) for n in p}} for p in rng.sample(pairs, 5)]
    out += [{"kind": "two", "parts": {n: x(n), f: 1.0}} for n, f in zip(rng.sample(PARTS, 5), rng.sample(FORMS, 5))]
    out += [{"kind": "two", "parts": {n: x(n), f"rk{p} other": unlisted(rng, p)}} for n, p in zip(rng.sample(PARTS, 4), (3, 3, 3, 2))]
    out += [{"kind": "another method of order 4", "parts": {"rk4 three eighths": [[1 / 3], [-1 / 3, 1], [1, -1, 1], [1 / 8, 3 / 8, 3 / 8, 1 / 8]]}}]
    out += [{"kind": "not in the list", "parts": {f"term_{n}": size(1e-6, 1e-2)}} for n in ("gradient_K", "metric_first", "lapse_derivatives")]
    out += [{"kind": "three", "parts": {n: x(n) for n in rng.sample(PARTS, 3)}} for _ in range(3)]
    out += [{"kind": "the time step", "ratio": rng.choice([0.5, 0.8, 1.25, 2.0])}, {"kind": "the start", "amplitude": rng.uniform(0.05, 0.15)}]
    for q in out:
        q.update(wave=dict(amplitude=rng.uniform(0.05, 0.15), wavelength=1.0, points=100, shifted=0))
    rng.shuffle(out)
    return out


def one(program, folder, i, q):
    env = {**os.environ, "CUDA_VISIBLE_DEVICES": "", "HIP_VISIBLE_DEVICES": "", "RAYON_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1"}
    base = f"{folder}/case_{i + 1:02}"
    os.makedirs(base)

    def other(name, wave=None, ratio=1.0, noise=0.0, parts=()):
        """A run of the "other code", written as the reader writes it."""
        w = wave or q["wave"]
        dt = 0.0025 * ratio
        plant = ":".join(["plant=parts", *map(str, GAP), *(f"{n}:{x!r}" for n, x in dict(parts).items() if not n.startswith("rk"))])
        table = next((np_.FORMS.get(n, x) for n, x in dict(parts).items() if n.startswith("rk")), None)
        method = ["method=" + ";".join(",".join(repr(float(v)) for v in r) for r in table)] if table else []
        start = f"{base}/{name}_start"
        case = ["case=wave2", *(f"{k}={v!r}" for k, v in w.items())]
        settings = ["formulation=z4c", "kappa1=0", "dissipation=0.02", "shift_coefficient=1", "eta=2"]
        subprocess.run([program, "evolve", start, *case, "t_end=0", *settings], check=True, env=env)
        subprocess.run([program, "evolve", f"{base}/{name}", f"from={start}/000000.state", f"dt={dt!r}", f"t_end={20 * dt!r}", "trace_free=1", f"noise={noise!r}", plant, *method], check=True, env=env)
        for p in glob.glob(f"{base}/{name}/*.state"):
            h, v = tr.read(p)
            keep = [f for f in h["fields"] if f != "Theta"]
            v = v.reshape(-1, len(h["fields"]))[:, [h["fields"].index(f) for f in keep]]
            et.write(p, h["time"], h["first"], h["spacing"][0], keep, v, {**et.SETTINGS, "dissipation": "0.02"} if name == "A" else {})

    other("A")
    if q["kind"] == "the time step":
        other("B", ratio=q["ratio"])
    elif q["kind"] == "the start":
        other("B", wave={**q["wave"], "amplitude": q["amplitude"]})
    elif q["kind"] == "nothing":
        other("B", noise=2e-16 if q["how"].startswith("rounding") else 0.0, parts={"term_damping": 0.5} if q["how"].startswith("a setting") else {})
    else:
        other("B", parts=q["parts"])
    done = subprocess.run([sys.executable, os.path.join(HERE, "name_parts.py"), program, base + "/A", base + "/B", base + "/work", "--json", base + ".json"], env=env, capture_output=True, text=True)
    with open(base + ".txt", "w") as f:
        f.write(done.stdout + done.stderr)
    alone = lambda name: np.array([(tr.read(f"{base}/{name}/{k:06}.state")[1] - tr.read(f"{base}/A/{k:06}.state")[1])[:, 0, 0].T for k in np_.STEPS])      # [time, field, point]
    seen, same = None, []
    if q["kind"] == "two":                                         # would the smaller part show? each alone in the "other code", without the tool's rules
        for n, x in q["parts"].items():
            other(n, parts={n: x})
        rms = np.array([np.sqrt((alone(n)**2).mean(-1)) for n in q["parts"]])
        seen = [float(np.max(np.where(rms[j] > 1e-13, rms[j] / np.maximum(rms[1 - j], 1e-300), 0))) for j in (0, 1)]
    for n in q.get("parts", {}):                                   # an unlisted method: which listed ones do the same, in the "other code"?
        if n in np_.FREE:
            if q["kind"] != "two":
                other(n, parts=q["parts"])
            e = alone(n)
            on = np.sqrt((e**2).mean(-1)) > 1e-13
            for f in FORMS:
                other(f, parts={f: 1.0})
                left = np.sqrt((((e - alone(f))**2).mean(-1))[on] / (e**2).mean(-1)[on])
                if np.sqrt((left**2).mean()) <= 0.07 and left.max() <= 0.12:
                    same.append(f)
    shutil.rmtree(base)
    return i, (json.load(open(base + ".json")) if done.returncode == 0 else {"answer": "failed", "text": done.stderr[-500:]}), (seen, same)


def judge(q, r, seen, same):
    got, planted = r.get("parts", {}), q.get("parts", {})
    kind = np_.kind
    more = (r.get("hint") or {"parts": {}})["parts"]

    def right(n, tol, form=True):
        """Is this name planted, with its number, or its order and, if asked for, its form?"""
        if n in PARTS:
            return n in planted and abs(got.get(n, more.get(n)) / planted[n] - 1) <= tol
        true = next((m for m in planted if kind(m) == kind(n)), None)
        if true is None or not form:
            return true is not None
        forms = [f for f in r["forms"] if kind(f) == kind(n)]
        if true in np_.FREE:                                       # an unlisted method: said to be so, or a listed one that does the same
            return n in np_.FREE or n in same
        return true in forms

    if q["kind"] in ("two", "three"):
        if r["answer"] == "not decided":
            return q["kind"] == "three" or min(seen) < 0.3
        both = r["answer"] == "two parts"
        if r["answer"] not in ("one part", "two parts") or q["kind"] == "two" and (both and more or not both and min(seen) >= 0.3):
            return False
        # every name right, every hint right, and what is not mentioned within the size that is said to be able to hide
        there = {kind(n) for n in [*got, *more]}
        size = lambda n: abs(planted[n]) if n in PARTS else 1.0
        return all(right(n, 0.1, False) for n in got) and all(right(n, 0.25, False) for n in more) and all(kind(n) in there or size(n) <= r["hidden"].get(kind(n), 0) for n in planted)
    if more:
        return False
    if q["kind"] == "one":
        return r["answer"] == "one part" and right(list(got)[0], 0.05)
    if q["kind"] == "another method of order 4":
        return r["answer"] in ("not decided", "nothing")
    return r["answer"] == ("not decided" if q["kind"] == "not in the list" else q["kind"])


def main(program, folder, seed, jobs, first):
    if os.path.exists(folder):
        sys.exit(f"{folder} is there already")
    if seed is None and subprocess.run(["git", "-C", HERE, "status", "--porcelain", "--", HERE, os.path.join(HERE, "../../../solver")], capture_output=True, text=True).stdout:
        sys.exit("refused: something here is not committed")
    os.makedirs(folder)
    digest = lambda p: hashlib.sha256(open(p, "rb").read()).hexdigest()
    sealed = folder + "/draws.json"
    with open(sealed, "w") as f:
        json.dump(draw(random.SystemRandom()) if seed is None else [q for q in draw(random.Random(seed)) if q["kind"] in ("two", "three") or any("other" in n for n in q.get("parts", {}))][:first], f, indent=1)
    print("draws sealed  ", digest(sealed), flush=True)
    draws, answers = json.load(open(sealed)), {}
    with concurrent.futures.ThreadPoolExecutor(jobs) as pool:
        for i, r, seen in pool.map(lambda a: one(program, folder, *a), enumerate(draws)):
            answers[i] = (r, seen)
    with open(folder + "/answers.json", "w") as f:
        json.dump([answers[i] for i in range(len(draws))], f, indent=1)
    print("answers sealed", digest(folder + "/answers.json"), flush=True)
    good, text = 0, lambda p: ", ".join(f"{n} {x:+.5g}" if n in PARTS or n.startswith("term") else n for n, x in p.items())
    results = []
    for i, q in sorted(enumerate(draws), key=lambda a: a[1]["kind"]):
        r, (seen, same) = answers[i]
        ok = judge(q, r, seen, same)
        good += ok
        results.append({"case": i + 1, "planted": {k: v for k, v in q.items() if k != "wave"}, "wave": q["wave"], "answer": {k: r.get(k) for k in ("answer", "text", "parts", "forms", "hint", "hidden")}, "second_shows": min(seen) if seen else None, "listed_that_do_the_same": same, "met": bool(ok)})
        planted = text(q["parts"]) if "parts" in q else str(q.get("how", q.get("ratio", q.get("amplitude", ""))))
        print(f"{'met   ' if ok else 'MISSED'} {q['kind']:15} {i + 1:2} {planted:52} -> {r['answer']}: {text(r['parts']) if r.get('parts') else r.get('text', '')[:110]}" + (f"; hint {text(r['hint']['parts'])}" if r.get("hint") else "") + (f"   [smaller part shows {min(seen):.2g}]" if seen else "") + (f"   [does the same: {', '.join(same)}]" if same else ""))
    verdict = f"{good} of {len(draws)} met" + ("" if seed is None else f" (a trial with seed {seed}, no proof)")
    print(verdict)
    with open(folder + "/parts.json", "w") as f:
        json.dump({"verdict": verdict, "draws_sha256": digest(sealed), "answers_sha256": digest(folder + "/answers.json"), "results": results}, f, indent=1)


if __name__ == "__main__":
    a, option = sys.argv[1:], {"--trial": None, "--jobs": 1, "--first": None}
    for flag in option:
        if flag in a:
            i = a.index(flag)
            option[flag] = int(a[i + 1])
            a = a[:i] + a[i + 2:]
    if len(a) != 2:
        sys.exit(__doc__)
    main(*a, option["--trial"], option["--jobs"], option["--first"])
