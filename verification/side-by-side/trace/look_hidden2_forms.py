#!/usr/bin/env python3
"""After the seal: which method of third order gives the second hidden run? python3 look_hidden2_forms.py PROGRAM KNOWN HIDDEN WORK (PLAN_FORMS.md, part 0)"""
import glob
import sys

import numpy as np

import name_parts as np_
import tracer as tr

METHODS = {                                                     # rows of the table, weights; sources in PLAN_FORMS.md
    "Kutta (the tool's)": [[1 / 2], [-1, 2], [1 / 6, 2 / 3, 1 / 6]],
    "Heun": [[1 / 3], [0, 2 / 3], [1 / 4, 0, 3 / 4]],
    "Ralston": [[1 / 2], [0, 3 / 4], [2 / 9, 1 / 3, 4 / 9]],
    "Shu and Osher": [[1], [1 / 4, 1 / 4], [1 / 6, 1 / 6, 2 / 3]],
}


class WithMethod(np_.Model):
    method = None

    def run(self, x):
        if self.method is None:
            return super().run(x)
        import subprocess
        words = "method=" + ";".join(",".join(repr(float(v)) for v in r) for r in self.method)
        subprocess.run([self.program, "evolve", self.work, f"from={self.start}", f"dt={self.dt!r}", f"t_end={self.steps[-1] * self.dt!r}", "trace_free=1", "plant=parts", words], env=self.env, check=True)
        return np.array([np_.pick(f"{self.work}/{k:06}.state", self.names) for k in self.steps])


program, a, b, work = sys.argv[1:]
pa, pb = (sorted(glob.glob(f + "/*.state")) for f in (a, b))
head = tr.read(pa[0])[0]
names = [f for f in head["fields"] if f != "chi"]
first = np.max([np.abs(np_.pick(p, head["fields"])).max(-1) for p in pa], axis=0)
size = tr.sizes(head["fields"], first)
size = np.where(size == 0, 1, size)[[head["fields"].index(f) for f in names]][None, :]
known, other = (np.array([np_.pick(p[k], names) for k in np_.STEPS]) for p in (pa, pb))
model = WithMethod(program, pa[0], tr.read(pa[1])[0]["time"], np_.STEPS, work, names, True)
fit = np_.Fit(model, other - known, size)
print("method of third order: what it leaves of hidden - known (mean, largest over fields and times)")
for name, m in METHODS.items():
    model.method = m
    mean, worst = fit.left(model.effect({}))
    print(f"  {name:20} {mean:8.2%} {worst:8.2%}  {'below 5 % and 10 %' if mean <= np_.MEAN and worst <= np_.WORST else 'not'}")
