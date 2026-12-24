#!/usr/bin/env python3
"""Which setting parts two runs of another code, one, two or none: python3 name_parts.py PROGRAM A B WORK [--json FILE]

A and B are folders of states (README.md) of the same code; the settings of A are in its headers. PROGRAM is trace_state. The rule, with what is
done about the differences known between that code and Roemer, is in RULE.md."""
import glob
import itertools
import json
import os
import shutil
import subprocess
import sys

import numpy as np

import tracer as tr

# name: (step for the derivative, the setting it stands for, its value from x)
PARTS = {
    "dissipation": (1.0, "dissipation", lambda s, x: float(s["dissipation"]) * (1 + x)),
    "eta": (0.01, "damping of the shift", lambda s, x: float(s["eta"]) * (1 + x)),
    "shift_source": (0.01, "coefficient of Gamma in the shift's rate", lambda s, x: 1 + x),
    "shift_lapse_power": (0.01, "power of the lapse in that coefficient", lambda s, x: x),
    "lapse_source": (0.01, "coefficient of the slicing (2 is 1+log)", lambda s, x: 2 * (1 + x)),
    "lapse_power": (0.01, "power of the lapse in the slicing (1 is 1+log)", lambda s, x: 1 + x),
    "lapse_advection": (0.1, "advection of the lapse", lambda s, x: 1 + x),
    "shift_advection": (0.1, "advection of the shift", lambda s, x: 1 + x),
    "rk3": (None, "time integration of third order", lambda s, x: 3),
    "rk2": (None, "time integration of second order", lambda s, x: 2),
}
STEPS = (1, 2, 5, 10, 20)
MEAN, WORST, APART = 0.05, 0.10, 3.0                 # what one or two parts may leave; how much worse the next best must be
START = 1e-13                                        # of a field's size: a start that differs by more is another start
SHOWS = 1e-12                                        # above this a difference counts, whatever its shape
SURE = 0.3                                           # a further part is sure to be noticed if somewhere it makes this share of the difference
MATTERS = 0.05                                       # what a second part must take away from the mean


class Model:
    """Roemer from the start of A, with parts changed."""

    def __init__(self, program, start, dt, steps, work, names, trace_free):
        self.program, self.start, self.dt, self.steps, self.work, self.names, self.trace_free = program, start, dt, steps, work, names, trace_free
        self.env = {**os.environ, "CUDA_VISIBLE_DEVICES": "", "HIP_VISIBLE_DEVICES": "", "RAYON_NUM_THREADS": "1"}
        self.known = {}
        self.zero = self.run({})

    def run(self, x):
        key = tuple(sorted((k, v) for k, v in x.items() if v != 0))
        if key not in self.known:
            shutil.rmtree(self.work, ignore_errors=True)
            words = ["plant=" + ":".join(["parts"] + [f"{k}:{float(v)!r}" for k, v in key])]
            done = subprocess.run([self.program, "evolve", self.work, f"from={self.start}", f"dt={self.dt!r}", f"t_end={self.steps[-1] * self.dt!r}", f"trace_free={int(self.trace_free)}", *words],
                                  env=self.env, capture_output=True, text=True)
            if done.returncode:
                raise tr.Refused(f"the run with {dict(key)} stopped: {done.stderr.strip().splitlines()[-1]}")
            self.known[key] = np.array([pick(f"{self.work}/{k:06}.state", self.names) for k in self.steps])
            shutil.rmtree(self.work)
        return self.known[key]

    def effect(self, x):
        return self.run(x) - self.zero


def pick(path, names):
    head, v = tr.read(path)
    return v.reshape(-1, len(head["fields"]))[:, [head["fields"].index(f) for f in names]].T        # [field, point]


def rounding(y):
    """The part of y [..., point] that is rounding, from its shortest waves: the effect of a setting on a resolved wave is smooth."""
    z = np.fft.rfft(y, axis=-1)
    n, high = y.shape[-1], y.shape[-1] // 4
    return np.sqrt(2 * (np.abs(z[..., high:-1])**2).mean(-1) * (n / 2)) / n


class Fit:
    def __init__(self, model, y, size):
        self.model, self.y = model, y
        self.rms = np.sqrt((y**2).mean(-1))
        self.noise = rounding(y)
        self.live = (self.rms > 5 * self.noise) & (self.rms > 1e-16 * size) | (np.abs(y).max(-1) > SHOWS * size)

    def left(self, m):
        """Mean and largest share of a field at a time that m leaves, without the rounding."""
        q = (((self.y - m)**2).mean(-1) - self.noise**2)[self.live] / self.rms[self.live]**2
        q = np.maximum(q, 0)
        return float(np.sqrt(q.mean())), float(np.sqrt(q.max()))

    def line(self, columns, y):
        w = 1 / self.rms[self.live][:, None]
        a = np.stack([(c[self.live] * w).ravel() for c in columns], 1)
        return np.linalg.lstsq(a, (y[self.live] * w).ravel(), rcond=None)[0]

    def solve(self, names, rounds=4):
        """The numbers of these parts by repeated straight lines, each from Roemer's own run at the last ones."""
        fixed = {n: 1.0 for n in names if PARTS[n][0] is None}
        free = [n for n in names if n not in fixed]
        x = {**fixed, **{n: 0.0 for n in free}}
        for _ in range(rounds if free else 0):
            here = self.model.effect(x)
            columns = [(self.model.effect({**x, n: x[n] + PARTS[n][0]}) - here) / PARTS[n][0] for n in free]
            if any(not np.abs(c[self.live]).any() for c in columns):
                break
            step = self.line(columns, self.y - here)
            x.update({n: float(np.clip(x[n] + s, -20, 20)) for n, s in zip(free, step)})
            if all(abs(s) <= 1e-6 * max(abs(x[n]), 1e-6) for n, s in zip(free, step)):
                break
        mean, worst = self.left(self.model.effect(x))
        return {"parts": x, "mean": mean, "worst": worst}


def hints(fit, best):
    """Further parts under the ones that are named, one after the other, at most three: each must take away two thirds of what is left before it,
    and twice as much as any other."""
    out = []
    while best["mean"] >= 1e-4 and len(out) < 3:
        there = [n for n in best["parts"] if PARTS[n][0] is None]
        more = sorted((fit.solve([*best["parts"], n]) for n in PARTS if n not in best["parts"] and not (there and PARTS[n][0] is None)), key=lambda r: r["mean"])
        if not (more[0]["mean"] <= best["mean"] / 3 and more[1]["mean"] >= 2 * more[0]["mean"]):
            break
        out.append(next(n for n in more[0]["parts"] if n not in best["parts"]))
        best = more[0]
    return {"parts": {n: best["parts"][n] for n in out}, "mean": best["mean"]} if out else None


def hidden(fit, best, unit):
    """For each part that is not named: how large its number could be without being noticed."""
    share = lambda n: float((np.sqrt((unit[n]**2).mean(-1))[fit.live] / fit.rms[fit.live]).max())
    return {n: SURE / max(share(n), 1e-300) for n in PARTS if n not in best["parts"]}


def name(program, a, b, work):
    out = {"answer": None}
    pa, pb = ({round(tr.read_head(p)[0]["time"], 12): p for p in sorted(glob.glob(f + "/*.state"))} for f in (a, b))
    ta, tb = sorted(pa), sorted(pb)
    ha, hb = tr.read(pa[ta[0]])[0], tr.read(pb[tb[0]])[0]
    if any(ha[k] != hb[k] for k in ("points", "spacing", "first")):
        return {**out, "answer": "the grid", "text": f"{ha['points']} points, spacing {ha['spacing'][0]:g}; {hb['points']}, {hb['spacing'][0]:g}"}
    names = [f for f in ha["fields"] if f in hb["fields"] and f != "chi"]
    first = [pick(p, ha["fields"]) for p in (pa[ta[0]], pb[tb[0]])]
    size = tr.sizes(ha["fields"], np.max([np.abs(pick(p, ha["fields"])).max(-1) for p in pa.values()], axis=0))
    size = np.where(size == 0, 1, size)
    off = np.abs(first[1] - first[0]).max(-1) / size
    if off.max() > START:
        gxx = [v[ha["fields"].index("gt_xx")] / v[ha["fields"].index("chi")] for v in first]
        half = [float(g.max() - g.min()) / 2 for g in gxx]
        return {**out, "answer": "the start", "text": f"{', '.join(f for f, o in zip(ha['fields'], off) if o > START)} differ, by up to {off.max():.3g} of the size; half the range of gamma_xx: {half[0]:.8g} and {half[1]:.8g}"}
    dt = [ta[1] - ta[0], tb[1] - tb[0]]
    if abs(dt[1] / dt[0] - 1) > 1e-9:
        return {**out, "answer": "the time step", "text": f"{dt[0]:.8g} and {dt[1]:.8g}; other parts are not looked for"}
    if len(ta) != len(tb) or np.abs(np.array(ta) - tb).max() > 1e-12:
        raise tr.Refused("the times differ")
    if all(np.array_equal(pick(pa[t], ha["fields"]), pick(pb[t], ha["fields"])) for t in ta):
        return {**out, "answer": "nothing", "text": "equal in every bit at every time"}

    steps = [k for k in STEPS if k < len(ta)]
    rows = [ha["fields"].index(f) for f in names]
    known, other = (np.array([pick(p[t[k]], names) for k in steps]) for p, t in ((pa, ta), (pb, tb)))
    y, size = other - known, size[rows][None, :]
    out["largest"] = float((np.abs(y).max(-1) / size).max())
    trace = max(largest_trace(pick(pa[ta[k]], ha["fields"]), ha["fields"]) for k in steps)
    out["trace"] = trace
    model = Model(program, pa[ta[0]], dt[0], steps, work, names, trace < 1e-14)
    out["gap"] = float((np.abs(known - model.zero).max(-1) / size).max())
    fit = Fit(model, y, size)
    out["live"] = sorted({f for k in range(len(steps)) for f, on in zip(names, fit.live[k]) if on})
    if not fit.live.any():
        least = {}
        for n, (h, _, _) in PARTS.items():
            e = model.effect({n: h or 1.0}) / (h or 1.0)
            least[n] = float(1 / max((np.sqrt((e**2).mean(-1)) / np.maximum(5 * fit.noise, 1e-16 * size)).max(), 1e-300))
        return {**out, "answer": "nothing", "text": "only rounding", "least": least}
    ones = sorted((fit.solve([n]) for n in PARTS), key=lambda r: r["mean"])
    unit = {n: model.effect({n: (h if h and h < 1 else 1.0)}) / (h if h and h < 1 else 1.0) for n, (h, _, _) in PARTS.items()}
    rough = []
    for pair in itertools.combinations(PARTS, 2):
        if all(PARTS[n][0] is None for n in pair):
            continue
        fixed = sum((unit[n] for n in pair if PARTS[n][0] is None), 0 * y)
        free = [n for n in pair if PARTS[n][0] is not None]
        c = fit.line([unit[n] for n in free], y - fixed)
        rough.append((fit.left(fixed + sum(v * unit[n] for v, n in zip(c, free)))[0], pair))
    twos = sorted((fit.solve(pair) for _, pair in sorted(rough)[:8]), key=lambda r: r["mean"])
    out.update(ones=ones[:4], twos=twos[:4])
    good = lambda r: r["mean"] <= MEAN and r["worst"] <= WORST
    if good(ones[0]):
        if ones[1]["mean"] > APART * max(ones[0]["mean"], MEAN / APART):
            return {**out, "answer": "one part", "parts": ones[0]["parts"], "hint": hints(fit, ones[0]), "hidden": hidden(fit, ones[0], unit)}
        return {**out, "answer": "not decided", "text": "two single parts do nearly as well"}
    if good(twos[0]):
        rest = min(r["mean"] for r in ones if list(r["parts"])[0] in twos[0]["parts"])
        if twos[1]["mean"] <= APART * max(twos[0]["mean"], MEAN / APART):
            return {**out, "answer": "not decided", "text": "two pairs do nearly as well"}
        if rest - twos[0]["mean"] < MATTERS:
            return {**out, "answer": "not decided", "text": "one part leaves too much, and a second takes too little of it away"}
        return {**out, "answer": "two parts", "parts": twos[0]["parts"], "hint": hints(fit, twos[0]), "hidden": hidden(fit, twos[0], unit)}
    return {**out, "answer": "not decided", "text": "no part of the list and no pair of them gives the difference: something that is not in the list, or more than two"}


def largest_trace(v, fields):
    m = lambda p: np.array([[v[fields.index(p + "".join(sorted(i + j)))] for j in "xyz"] for i in "xyz"]).transpose(2, 0, 1)
    return float(np.abs(np.einsum("nij,nij->n", np.linalg.inv(m("gt_")), m("At_"))).max())


def page(r, settings):
    value = lambda n, x: f"{n} ({PARTS[n][1]}): " + (f"x = {x:+.5g}, value {PARTS[n][2](settings, x):.6g}" if PARTS[n][0] else f"order {PARTS[n][2](settings, x)}")
    out = [f"ANSWER  {r['answer']}" + (f": {r['text']}" if r.get("text") else "")]
    out += [f"        {value(n, x)}" for n, x in r.get("parts", {}).items()]
    if r.get("hint"):
        out += [f"HINT    further, smaller, not counted in the answer: {value(n, x)}" for n, x in r["hint"]["parts"].items()] + [f"        with this {100 * r['hint']['mean']:.2g} % is left"]
    if "hidden" in r:
        out += ["Could be there unnoticed, |x| up to: " + "; ".join(f"{n} {v:.2g}" if PARTS[n][0] else f"{n} {'yes' if v >= 1 else 'no'}" for n, v in r["hidden"].items())]
    if "largest" in r:
        out += ["", f"Largest difference {r['largest']:.3g} of the field's size; A against Roemer {r['gap']:.3g}; trace of At in A {r['trace']:.1e}, so Roemer's is {'taken out after every step' if r['trace'] < 1e-14 else 'left'}",
                f"Fields above rounding: {', '.join(r['live']) or 'none'}"]
    if "least" in r:
        out += ["What would have been seen, |x| above: " + "; ".join(f"{n} {v:.1g}" for n, v in r["least"].items())]
    for title, k in (("One part", "ones"), ("Two parts", "twos")):
        if k in r:
            out += [f"{title}, what is left (mean, largest):"] + [f"  {100 * q['mean']:7.3g} % {100 * q['worst']:7.3g} %  " + ", ".join(f"{n} {x:+.4g}" for n, x in q["parts"].items()) for q in r[k]]
    return out


def main(argv):
    to = None
    if "--json" in argv:
        i = argv.index("--json")
        to, argv = argv[i + 1], argv[:i] + argv[i + 2:]
    if len(argv) != 4:
        sys.exit(__doc__)
    try:
        r = name(*argv)
    except tr.Refused as e:
        sys.exit(f"refused: {e}")
    print("\n".join(page(r, tr.read_head(sorted(glob.glob(argv[1] + "/*.state"))[0])[0]["settings"])))
    if to:
        with open(to, "w") as f:
            json.dump(r, f, indent=1)


if __name__ == "__main__":
    main(sys.argv[1:])
