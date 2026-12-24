#!/usr/bin/env python3
"""name_parts.py on plants of our own: python3 try_parts.py PROGRAM FOLDER [--trial SEED [--first N]] [--jobs N]

The "other code" is Roemer made different: Z4c without damping in the place of BSSN (its Theta is thrown away), the second derivatives of the metric
1e-5 stronger, the trace of At taken out after every step. The draws come from the operating system and are opened when all answers are written;
--trial takes them from a seed and is no proof."""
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
PARTS = list(np_.PARTS)
GAP = ["term_metric_second", 1e-5]


def draw(rng):
    size = lambda lo, hi: rng.choice([-1, 1]) * 10 ** rng.uniform(math.log10(lo), math.log10(hi))
    x = lambda n: 1.0 if n in ("rk3", "rk2") else rng.uniform(1, 5) if n == "dissipation" and rng.random() < 0.5 else size(0.05, 0.9)
    out = [{"kind": "nothing", "how": h} for h in ("the same run", "a setting that does nothing", "rounding at the start", "rounding at the start")]
    out += [{"kind": "one", "parts": {n: x(n)}} for n in PARTS]
    pairs = [(a, b) for i, a in enumerate(PARTS) for b in PARTS[i + 1:] if (a, b) != ("rk3", "rk2")]
    out += [{"kind": "two", "parts": {n: x(n) for n in p}} for p in rng.sample(pairs, 14)]
    out += [{"kind": "not in the list", "parts": {f"term_{n}": size(1e-6, 1e-2)}} for n in ("gradient_K", "metric_first", "lapse_derivatives")]
    out += [{"kind": "three", "parts": {n: x(n) for n in rng.sample(PARTS[:-2], 3)}} for _ in range(3)]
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
        plant = ":".join(["plant=parts", *map(str, GAP), *(f"{n}:{x!r}" for n, x in dict(parts).items())])
        start = f"{base}/{name}_start"
        case = ["case=wave2", *(f"{k}={v!r}" for k, v in w.items())]
        settings = ["formulation=z4c", "kappa1=0", "dissipation=0.02", "shift_coefficient=1", "eta=2"]
        subprocess.run([program, "evolve", start, *case, "t_end=0", *settings], check=True, env=env)
        subprocess.run([program, "evolve", f"{base}/{name}", f"from={start}/000000.state", f"dt={dt!r}", f"t_end={20 * dt!r}", "trace_free=1", f"noise={noise!r}", plant], check=True, env=env)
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
    seen = None
    if q["kind"] == "two":                                         # would the smaller part show? each alone in the "other code", without the tool's rules
        a = {n: [tr.read(f"{base}/{n}/{k:06}.state") for k in np_.STEPS] for n in ("A",)}
        e = []
        for n, x in q["parts"].items():
            other(n, parts={n: x})
            e.append([(v - w)[:, 0, 0] for (h, v), (_, w) in zip([tr.read(f"{base}/{n}/{k:06}.state") for k in np_.STEPS], a["A"])])
        rms = np.sqrt((np.array(e)**2).mean(2))                    # [part, time, field]
        seen = [float(np.max(np.where(rms[j] > 1e-13, rms[j] / np.maximum(rms[1 - j], 1e-300), 0))) for j in (0, 1)]
    shutil.rmtree(base)
    return i, (json.load(open(base + ".json")) if done.returncode == 0 else {"answer": "failed", "text": done.stderr[-500:]}), seen


def judge(q, r, seen):
    h = r.get("hint")
    if h and q["kind"] in ("two", "three"):                        # a hint must be right as well
        if h["further"] not in q["parts"] or abs(h["parts"][h["further"]] / q["parts"][h["further"]] - 1) > 0.25:
            return False
    elif h:
        return False
    got, close = r.get("parts", {}), lambda n, tol: n in r.get("parts", {}) and abs(r["parts"][n] / q["parts"][n] - 1) <= tol
    named = [*got, *([h["further"]] if h else [])]
    if q["kind"] in ("two", "three") and got:                      # what is not named must be said to be possible
        if any(n not in named and not abs(x) <= r["hidden"].get(n, 0) for n, x in q["parts"].items()):
            return False
    if q["kind"] == "one":
        n = list(q["parts"])[0]
        return r["answer"] == "one part" and close(n, 0.05)
    if q["kind"] == "two":
        if r["answer"] == "two parts":
            return set(got) == set(q["parts"]) and not h and all(close(n, 0.1) for n in got)
        if min(seen) >= 0.3:
            return False
        return r["answer"] == "one part" and close(list(got)[0], 0.1) or r["answer"] == "not decided"
    if q["kind"] == "three":                                       # never two without a word of the third: a hint, or the size at which it could hide
        return r["answer"] == "not decided" or r["answer"] == "two parts" and all(close(n, 0.1) for n in got)
    if q["kind"] == "not in the list":
        return r["answer"] == "not decided"
    return r["answer"] == q["kind"]


def main(program, folder, seed, jobs, first):
    if os.path.exists(folder):
        sys.exit(f"{folder} is there already")
    if seed is None and subprocess.run(["git", "-C", HERE, "status", "--porcelain", "--", HERE, os.path.join(HERE, "../../../solver")], capture_output=True, text=True).stdout:
        sys.exit("refused: something here is not committed")
    os.makedirs(folder)
    digest = lambda p: hashlib.sha256(open(p, "rb").read()).hexdigest()
    sealed = folder + "/draws.json"
    with open(sealed, "w") as f:
        json.dump(draw(random.SystemRandom() if seed is None else random.Random(seed))[:first if seed is not None else None], f, indent=1)
    print("draws sealed  ", digest(sealed), flush=True)
    draws, answers = json.load(open(sealed)), {}
    with concurrent.futures.ThreadPoolExecutor(jobs) as pool:
        for i, r, seen in pool.map(lambda a: one(program, folder, *a), enumerate(draws)):
            answers[i] = (r, seen)
    with open(folder + "/answers.json", "w") as f:
        json.dump([answers[i] for i in range(len(draws))], f, indent=1)
    print("answers sealed", digest(folder + "/answers.json"), flush=True)
    good, text = 0, lambda p: ", ".join(f"{n} {x:+.5g}" for n, x in p.items())
    results = []
    for i, q in sorted(enumerate(draws), key=lambda a: a[1]["kind"]):
        r, seen = answers[i]
        ok = judge(q, r, seen)
        good += ok
        results.append({"case": i + 1, "planted": {k: v for k, v in q.items() if k != "wave"}, "wave": q["wave"], "answer": {k: r.get(k) for k in ("answer", "text", "parts", "hint", "hidden")}, "second_shows": min(seen) if seen else None, "met": bool(ok)})
        planted = text(q["parts"]) if "parts" in q else str(q.get("how", q.get("ratio", q.get("amplitude", ""))))
        print(f"{'met   ' if ok else 'MISSED'} {q['kind']:15} {i + 1:2} {planted:52} -> {r['answer']}: {text(r['parts']) if r.get('parts') else r.get('text', '')[:110]}" + (f"; hint {r['hint']['further']} {r['hint']['parts'][r['hint']['further']]:+.4g}" if r.get("hint") else "") + (f"   [smaller part shows {min(seen):.2g}]" if seen else ""))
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
