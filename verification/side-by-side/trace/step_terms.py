#!/usr/bin/env python3
"""Which term parts two series of a code that writes states but no rates: python3 step_terms.py PROGRAM A B STEP FOLDER [--dt DT]

A and B are folders of states with the same start. Roemer runs from the start of A for STEP steps, once as it is and once for each term with a
little more of it. What that changes, for a whole more of the term, is written as the "terms", the state of A after STEP steps as the "rates", and
tracer.py rates finds the term. So the other code's own rates are not needed; that Roemer has the same term in the same form is assumed.
chi is left out: where a code evolves phi, its dissipation acts on phi, and that is another rate for chi."""
import glob
import os
import shutil
import subprocess
import sys

import numpy as np

import read_einstein_toolkit as et
import tracer as tr

TERMS = ["dissipation", "damping", "advection", "lapse_derivatives", "shift_derivatives", "gradient_K", "metric_second", "metric_first", "no_derivatives"]


def build(program, a, b, step, folder, dt=None):
    shutil.rmtree(folder, ignore_errors=True)
    os.makedirs(folder)
    pa, pb = (sorted(glob.glob(x + "/*.state")) for x in (a, b))
    start, first = tr.read(pa[0])
    if not np.array_equal(first.view(np.uint64), tr.read(pb[0])[1].view(np.uint64)):
        sys.exit("the two do not start from the same state")
    dt = dt or tr.read(pa[1])[0]["time"]
    env = {**os.environ, "CUDA_VISIBLE_DEVICES": "", "HIP_VISIBLE_DEVICES": "", "RAYON_NUM_THREADS": "4"}

    def ours(*words):
        out = folder + "/run"
        shutil.rmtree(out, ignore_errors=True)
        subprocess.run(["nice", "-n", "19", program, "evolve", out, f"from={pa[0]}", f"dt={dt!r}", f"t_end={step * dt!r}", f"every={step}", *words], check=True, env=env, stderr=subprocess.DEVNULL)
        head, v = tr.read(f"{out}/{step:06}.state")
        shutil.rmtree(out)
        return head["fields"], v.reshape(-1, len(head["fields"]))

    names = [f for f in start["fields"] if f != "chi"]
    write = lambda name, time, v, term=None: et.write(f"{folder}/{name}.state", time, start["first"], start["spacing"][0], names, v, {}, "rates", term)
    for name, p in (("rates", pa[step]), ("other", pb[step])):
        head, v = tr.read(p)
        write(name, head["time"], v.reshape(-1, len(head["fields"]))[:, [head["fields"].index(f) for f in names]])
        time = head["time"]
    fields, plain = ours()
    pick = [fields.index(f) for f in names]
    for term in TERMS:
        more = 1.0 if term == "dissipation" else 1e-4
        _, v = ours(f"plant=term:{term}:{more}")
        write(f"term_{term}", time, ((v - plain) / more)[:, pick], term)
    return plain[:, pick], names


if __name__ == "__main__":
    a = sys.argv[1:]
    dt = None
    if "--dt" in a:
        i = a.index("--dt")
        dt = float(a[i + 1])
        a = a[:i] + a[i + 2:]
    if len(a) != 5:
        sys.exit(__doc__)
    build(a[0], a[1], a[2], int(a[3]), a[4], dt)
