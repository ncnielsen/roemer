#!/usr/bin/env python3
"""The proof of PLAN.md: python3 prove.py PROGRAM FOLDER [--seed N]     PROGRAM = target/release/examples/trace_state

Draws the plants, runs, asks the tracer (which is told nothing of them) and holds its answers against the criteria. The seed of the proof is
20261224; any other is a trial and says so."""
import json
import math
import os
import random
import shutil
import subprocess
import sys

import numpy as np

import tracer as tr

PROOF = 20261224
EVOLVED = ["lapse_derivatives", "gradient_K", "metric_second", "metric_first", "no_derivatives"]
ALL = ["dissipation", "damping", "advection", "lapse_derivatives", "shift_derivatives", "gradient_K", "metric_second", "metric_first", "no_derivatives"]
DT = 0.0125


def main(program, folder, seed):
    rng = random.Random(seed)
    log = lambda lo, hi: 10 ** rng.uniform(math.log10(lo), math.log10(hi))
    plan = {"a": [log(1e-3, 1e-1) for _ in range(5)], "b2": [(rng.choice(EVOLVED), log(1e-9, 1e-7)) for _ in range(5)]}
    spike = lambda lo: dict(step=rng.randint(40, 280), point=rng.randrange(20), field=rng.randrange(22), size=rng.choice([-1, 1]) * log(lo, 1e-4))
    plan["d"], plan["e"] = [spike(1e-7) for _ in range(5)], [spike(1e-5) for _ in range(3)]

    os.makedirs(folder, exist_ok=True)
    f = lambda name: os.path.join(folder, name)
    env = {**os.environ, "CUDA_VISIBLE_DEVICES": "", "HIP_VISIBLE_DEVICES": "", "RAYON_NUM_THREADS": "4"}

    def run(*words):
        subprocess.run(["nice", "-n", "19", program, *words], check=True, env=env)

    def evolve(name, *words, case="wave", t_end=4, every=1):
        shutil.rmtree(f(name), ignore_errors=True)
        run("evolve", f(name), f"case={case}", f"t_end={t_end}", f"every={every}", *words)

    results = []

    def ask(name, a, checks):
        """The tracer's page and the checks of its answer."""
        s = tr.states(f(a), f(name))
        r = tr.trace(s)
        books = tr.ledgers(s)
        with open(f(name + ".txt"), "w") as out:
            out.write("\n".join(tr.page(r, books)) + "\n")
        record(name, checks(r), r)
        shutil.rmtree(f(name))

    def record(name, checks, answer):
        ok = all(bool(c[1]) for c in checks)
        results.append({"run": name, "met": ok, "checks": [[c[0], bool(c[1]), c[2]] for c in checks], "answer": answer})
        print(f"{name:6} {'met   ' if ok else 'MISSED'} " + "; ".join(f"{'' if c[1] else 'MISSED '}{c[0]}: {c[2]}" for c in checks), flush=True)

    evolve("A")
    base = tr.states(f("A"), f("A"))
    heads = tr.read(f("A/000000.state"))[0]["fields"]
    size = tr.sizes(heads, np.max([np.abs(tr.read(p)[1]).reshape(-1, 22).max(0) for p in sorted(tr.glob.glob(f("A/*.state")))], axis=0))
    assert base.equal

    # none and noise
    evolve("none")
    ask("none", "A", lambda r: [("same in every bit", r["identical"], r["identical"]), ("no time, place, shape", (r["levels"], r["place"], r["shape"]) == ([], None, None), "none given")])
    evolve("noise", "noise=1e-14")
    ask("noise", "A", lambda r: [("a difference", not r["identical"], f"{r['largest']:.1e}"), ("none above 1e-10", (r["levels"], r["place"], r["shape"]) == ([], None, None), r["place"])])

    # the rates of one state
    state = f"A/{round(1 / DT):06}.state"
    run("rates", f(state), f("rates_A"))
    run("rates", f("A/000000.state"), f("rates_0"))
    start = tr.read(f("rates_0/rates.state"))[1]

    def part(name, words, term, factor):
        run("rates", f(state), f("rates_B"), *words)
        r = tr.rates(f("rates_A"), f("rates_B/rates.state"))
        good = r["term"] == term and "factor" in r and abs(r["factor"] / factor - 1) < 0.01
        return ("part", good, f"{r['term']} x {r.get('factor', float('nan')):.5g} (planted {term} x {factor:.5g})")

    raw = lambda name, k: np.frombuffer(open(f(f"{name}/{k:06}.state"), "rb").read()[-20 * 22 * 8:], dtype="<f8").reshape(20, 22)

    def tenth(words):
        """Without any of the tracer's code: when a run with a tenth of the plant passes a tenth of each level."""
        evolve("tenth", *words)
        worst = [float((np.abs(raw("tenth", k) - raw("A", k)) / size).max()) for k in range(321)]
        shutil.rmtree(f("tenth"))
        return {level: next((k * DT for k, v in enumerate(worst) if v >= level / 10), None) for level in tr.LEVELS}

    def steady(name, words, term, factor, small):
        run("rates", f("A/000000.state"), f("rates_B"), *words)
        speed = float((np.abs(tr.read(f("rates_B/rates.state"))[1] - start).reshape(-1, 22).max(0) / size).max())
        which = part(name, words, term, factor)
        own = tenth(small)

        def checks(r):
            out, judged = [], 0
            for level in tr.LEVELS:
                expected = level / speed if speed else math.inf
                if expected < 0.25:
                    judged += 1
                    found = next((v["t"] for v in r["levels"] if v["level"] == level), math.inf)
                    out.append((f"time of {level:.0e}", abs(found - expected) <= max(0.25 * expected, DT * (1 + 1e-9)), f"{found:.4g} (expected {expected:.3g})"))
            found = {v["level"]: v["t"] for v in r["levels"]}
            wrong = [v for v in tr.LEVELS if (v in found) != (own[v] is not None) or v in found and abs(found[v] - own[v]) > DT * (1 + 1e-9)]
            out.append(("added: times against a tenth of the plant", not wrong, ", ".join(f"{v:.0e}: {found.get(v)} and {own[v]}" for v in tr.LEVELS if v in found or own[v] is not None)))
            if not judged:
                out.append(("time", True, "no level is expected before 0.25: not judged"))
            g = r["shape"] or {"shape": None}
            return out + [("place", r["place"] == "spread over the grid", r["place"]), power(g), which]
        return checks

    def power(g):
        return ("shape", g["shape"] == "power of time" and 0.75 <= g["leading_power"] <= 1.25, f"{g['shape']}, leading power {g.get('leading_power', float('nan')):.2f}")

    for i, x in enumerate(plan["a"]):
        words = [f"dissipation={0.02 * (1 + x)!r}"]
        evolve(f"a{i + 1}", *words)
        ask(f"a{i + 1}", "A", steady(f"a{i + 1}", words, "dissipation", x, [f"dissipation={0.02 * (1 + x / 10)!r}"]))
    for term in ALL:
        record("b1", [part("b1", [f"plant=term:{term}:0.001"], term, 0.001)], None)
    for i, (term, x) in enumerate(plan["b2"]):
        words = [f"plant=term:{term}:{x!r}"]
        evolve(f"b2_{i + 1}", *words)
        ask(f"b2_{i + 1}", "A", steady(f"b2_{i + 1}", words, term, x, [f"plant=term:{term}:{x / 10!r}"]))

    # the edge
    evolve("box", case="box", t_end=6, every=2)
    evolve("c", "plant=edge:1e-6", case="box", t_end=6, every=2)
    ask("c", "box", lambda r: [
        ("place", r["place"] == "the outer edge", r["place"]),
        ("shape", r["shape"]["shape"] == "inward from the edge" and 0.85 <= r["shape"]["speed"] <= 1.15, f"{r['shape']['shape']}, speed {r['shape'].get('speed', float('nan')):.3f}"),
        ("time", r["levels"][0]["t"] == 0.25 and r["levels"][0]["after"] == 0, f"by {r['levels'][0]['t']}")])
    shutil.rmtree(f("box"))

    # jumps
    def jump(q):
        def checks(r):
            j = next(iter(r["jumps"]), None)
            if j is None:
                return [("jump", False, "none found")]
            return [("time", abs(j["after"] - (q["step"] - 1) * DT) < 1e-9 and abs(j["until"] - q["step"] * DT) < 1e-9, f"{j['after']:.4f} to {j['until']:.4f} (planted at {q['step'] * DT:.4f})"),
                    ("point", j["point"]["index"] == [q["point"], 0, 0] and j["place"] == "one point", f"{j['point']['index'][0]}, {j['place']}"),
                    ("field", j["field"] == heads[q["field"]], j["field"]),
                    ("size", abs(j["size"] / q["size"] - 1) < 0.01, f"{j['size']:.4g} (planted {q['size']:.4g})")]
        return checks

    value = lambda q: f"plant=value:{q['step']}:{q['point']}:{heads[q['field']]}:{float(q['size'] * size[q['field']])!r}"
    for i, q in enumerate(plan["d"]):
        evolve(f"d{i + 1}", value(q))
        ask(f"d{i + 1}", "A", lambda r: [("shape", r["shape"]["shape"] == "jump", r["shape"]["shape"]), ("place", r["place"] == "one point", r["place"])] + jump(q)(r))
    for i, q in enumerate(plan["e"]):
        evolve(f"e{i + 1}", value(q), "dissipation=0.022")
        ask(f"e{i + 1}", "A", lambda r: [power(r["shape"])] + jump(q)(r))

    missed = [r["run"] for r in results if not r["met"]]
    verdict = ("PASSED" if not missed else "NOT PASSED: missed " + ", ".join(missed)) if seed == PROOF else f"a trial with seed {seed}, not the proof; missed: {', '.join(missed) or 'nothing'}"
    print(verdict)
    with open(f("proof.json"), "w") as out:
        json.dump({"seed": seed, "verdict": verdict, "plants": plan, "results": results}, out, indent=1)
    return 0 if not missed else 1


if __name__ == "__main__":
    a = sys.argv[1:]
    n = PROOF
    if "--seed" in a:
        i = a.index("--seed")
        n = int(a[i + 1])
        a = a[:i] + a[i + 2:]
    if len(a) != 2:
        sys.exit(__doc__)
    sys.exit(main(*a, n))
