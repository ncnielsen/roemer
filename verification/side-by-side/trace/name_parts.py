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
}
# Time integration is one kind of setting with several forms: the methods in use, by their tables (rows from the second on, then the weights). Sources: PLAN_FORMS.md
FORMS = {
    "rk3 Kutta": [[1 / 2], [-1, 2], [1 / 6, 2 / 3, 1 / 6]],
    "rk3 Heun": [[1 / 3], [0, 2 / 3], [1 / 4, 0, 3 / 4]],
    "rk3 Ralston": [[1 / 2], [0, 3 / 4], [2 / 9, 1 / 3, 4 / 9]],
    "rk3 Shu-Osher": [[1], [1 / 4, 1 / 4], [1 / 6, 1 / 6, 2 / 3]],
    "rk3 SSP(4,3)": [[1 / 2], [1 / 2, 1 / 2], [1 / 6, 1 / 6, 1 / 6], [1 / 6, 1 / 6, 1 / 6, 1 / 2]],
    "rk2 midpoint": [[1 / 2], [0, 1]],
    "rk2 Heun": [[1], [1 / 2, 1 / 2]],
    "rk2 Ralston": [[2 / 3], [1 / 4, 3 / 4]],
}
CLASSICAL = [[1 / 2], [0, 1 / 2], [0, 0, 1], [1 / 6, 1 / 3, 1 / 3, 1 / 6]]
# Any other method of that order: its error is a sum of four terms (order 3) or two (order 2), so a mixture of the classical method and as many
# others with free weights, which is again a method of that order, does what it does.
FREE = {"rk3 other": ("rk3 Kutta", "rk3 Heun", "rk3 Ralston", "rk3 SSP(4,3)"), "rk2 other": ("rk2 midpoint", "rk2 Heun")}
ALL = [*PARTS, *FORMS]
ORDER = {"rk3": "third", "rk2": "second"}
STEPS = (1, 2, 5, 10, 20)
MEAN, WORST, APART = 0.05, 0.10, 3.0                 # what one or two parts may leave; how much worse the next best must be
START = 1e-13                                        # of a field's size: a start that differs by more is another start
SHOWS = 1e-12                                        # above this a difference counts, whatever its shape
SURE = 0.3                                           # a further part is sure to be noticed if somewhere it makes this share of the difference
WEIGHT = 15.0                                        # the largest weight of a listed method in a mixture that is still taken for a method in time
MATTERS = 0.05                                       # what a second part must take away from the mean


def kind(n):
    """A setting itself, or the order of a method in time."""
    return n.split()[0]


def kinds(r):
    return {kind(n) for n in r["parts"]}


def mixture(weights):
    """One table for the classical method and others, each with its weight: their stages side by side."""
    if list(weights.values()) == [1.0]:
        return FORMS[list(weights)[0]]
    rows, last = [], []
    for table, w in [(CLASSICAL, 1 - sum(weights.values())), *((FORMS[n], w) for n, w in weights.items())]:
        there = len(rows)
        rows += [[0.0] * there + list(r) for r in ([], *table[:-1])]
        last += [w * b for b in table[-1]]
    return [*rows[1:], last]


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
            words = ["plant=" + ":".join(["parts"] + [f"{k}:{float(v)!r}" for k, v in key if k in PARTS])]
            weights = {k: v for k, v in key if k in FORMS}
            if weights:
                words.append("method=" + ";".join(",".join(repr(float(v)) for v in r) for r in mixture(weights)))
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
        """The numbers of these parts by repeated straight lines, each from Roemer's own run at the last ones.
        NAMES: settings (one number each), methods in time (no number) and "other" methods (a weight for each of the mixture)."""
        x = {n: 1.0 for n in names if n in FORMS}
        free = [m for n in names if n not in FORMS for m in FREE.get(n, (n,))]
        width = {n: PARTS[n][0] if n in PARTS else 1.0 for n in free}
        x.update({n: 0.0 for n in free})
        for _ in range(rounds if free else 0):
            here = self.model.effect(x)
            # (a method's weight acts in a straight line: its effect is the method's own)
            columns = [self.model.effect({n: 1.0}) if n in FORMS else (self.model.effect({**x, n: x[n] + width[n]}) - here) / width[n] for n in free]
            if any(not np.abs(c[self.live]).any() for c in columns):
                break
            step = self.line(columns, self.y - here)
            x.update({n: float(np.clip(x[n] + s, *((-20, 20) if n in PARTS else (-2 * WEIGHT, 2 * WEIGHT)))) for n, s in zip(free, step)})
            if all(abs(s) <= 1e-6 * max(abs(x[n]), 1e-6) for n, s in zip(free, step)):
                break
        mean, worst = self.left(self.model.effect(x))
        if any(abs(x[n]) > WEIGHT for n in free if n in FORMS):     # no method in use: the mixture stands in for something else
            mean = worst = np.inf
        return {"parts": {n: x.get(n, 1.0) for n in names}, "mean": mean, "worst": worst, **({"weights": {n: x[n] for n in free if n in FORMS}} if any(n in FREE for n in names) else {})}


def hints(fit, best, unit):
    """Further parts under the ones that are named, one after the other, at most three: each must take away two thirds of what is left before it,
    and twice as much as any other kind."""
    out = []
    while best["mean"] >= 1e-4 and len(out) < 3:
        timed = any(n in FORMS for n in best["parts"])
        here = fit.model.effect(best["parts"])
        add = [n for n in ALL if n not in best["parts"] and not (timed and n in FORMS)]
        add.sort(key=lambda n: fit.left(here + (unit[n] if n in FORMS else fit.line([unit[n]], fit.y - here)[0] * unit[n]))[0])
        few = [n for n in add if kind(n) in list(dict.fromkeys(map(kind, add)))[:3]]      # the three best kinds by a straight line
        more = sorted((fit.solve([*best["parts"], n]) for n in few), key=lambda r: r["mean"])
        others = [r for r in more if kinds(r) != kinds(more[0])]
        if not (more[0]["mean"] <= best["mean"] / 3 and others[0]["mean"] >= 2 * more[0]["mean"]):
            break
        out.append(next(n for n in more[0]["parts"] if n not in best["parts"]))
        best = more[0]
    return {"parts": {n: best["parts"][n] for n in out}, "mean": best["mean"]} if out else None


def hidden(fit, best, unit):
    """For each kind that is not named: how large its number could be without being noticed."""
    share = lambda n: float((np.sqrt((unit[n]**2).mean(-1))[fit.live] / fit.rms[fit.live]).max())
    out = {}
    for n in ALL:
        if kind(n) not in kinds(best):
            out[kind(n)] = min(out.get(kind(n), np.inf), SURE / max(share(n), 1e-300))
    return out


def good(r):
    return r["mean"] <= MEAN and r["worst"] <= WORST


def close(best, others):
    """Those of the others that do nearly as well."""
    return [r for r in others if r is not best and r["mean"] <= APART * max(best["mean"], MEAN / APART)]


def decide(ones, twos, frees, free_twos):
    """The answer, from what is left by one part, by two, by an unlisted method in time, and by that with one part."""
    no = lambda text: {"answer": "not decided", "text": text}

    def yes(best, rivals):
        forms = sorted({n for r in [best, *rivals] for n in r["parts"] if n in FORMS})
        return {"answer": "one part" if len(best["parts"]) == 1 else "two parts", "parts": best["parts"], "forms": forms, "best": best}

    def needed(best, alone):
        return min(r["mean"] for r in alone if set(r["parts"]) < set(best["parts"])) - best["mean"] >= MATTERS

    one = ones[0]
    if good(one):
        rivals = close(one, ones)
        return no("two single parts do nearly as well") if any(kinds(r) != kinds(one) for r in rivals) else yes(one, rivals)
    two, free = twos[0], frees[0]
    if good(two) and good(free):
        if two["mean"] > free["mean"] / APART and free["mean"] > two["mean"] / APART:
            return no("two parts, and one unlisted method in time, do nearly as well")
        two, free = (two, None) if two["mean"] <= free["mean"] else (None, free)
    if free and good(free):
        return no("unlisted methods in time of two orders do nearly as well") if close(free, frees) else yes(free, [])
    if two and good(two):
        rivals = close(two, twos)
        if any(kinds(r) != kinds(two) for r in rivals):
            return no("two pairs do nearly as well")
        return yes(two, rivals) if needed(two, ones) else no("one part leaves too much, and a second takes too little of it away")
    both = free_twos[0]
    if good(both):
        if close(both, free_twos) or close(both, twos):
            return no("two pairs do nearly as well")
        return yes(both, []) if needed(both, [*ones, *frees]) else no("one part leaves too much, and a second takes too little of it away")
    return no("no part of the list and no pair of them gives the difference: something that is not in the list, or more than two")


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
        for n in ALL:
            h = PARTS[n][0] if n in PARTS else 1.0
            e = model.effect({n: h or 1.0}) / (h or 1.0)
            least[n] = float(1 / max((np.sqrt((e**2).mean(-1)) / np.maximum(5 * fit.noise, 1e-16 * size)).max(), 1e-300))
        return {**out, "answer": "nothing", "text": "only rounding", "least": least}
    ones = sorted((fit.solve([n]) for n in ALL), key=lambda r: r["mean"])
    width = {n: min(PARTS[n][0], 1.0) if n in PARTS else 1.0 for n in ALL}
    unit = {n: model.effect({n: h}) / h for n, h in width.items()}

    def rough(pair):
        fixed = sum((unit[n] for n in pair if n in FORMS), 0 * y)
        columns = [unit[m] for n in pair if n not in FORMS for m in FREE.get(n, (n,))]
        c = fit.line(columns, y - fixed)
        return fit.left(fixed + sum(v * u for v, u in zip(c, columns)))[0]

    def best(pairs, many):
        return sorted((fit.solve(p) for _, p in sorted((rough(p), p) for p in pairs)[:many]), key=lambda r: r["mean"])

    out["ones"], twos, frees, free_twos = ones[:4], None, None, None
    if not good(ones[0]):                                          # what is more than one part is looked for only then
        twos = best([p for p in itertools.combinations(ALL, 2) if p[0] in PARTS], 8)
        frees = best([(n,) for n in FREE], 2)
        out.update(twos=twos[:4], frees=frees)
        if not (good(twos[0]) or good(frees[0])):
            free_twos = best(list(itertools.product(PARTS, FREE)), 3)
            out.update(free_twos=free_twos)
    r = decide(ones, twos, frees, free_twos)
    if "best" in r:
        named = r.pop("best")
        r["hidden"] = hidden(fit, named, unit)
        r["hint"] = None if "weights" in named else hints(fit, named, unit)
    return {**out, **r}


def largest_trace(v, fields):
    m = lambda p: np.array([[v[fields.index(p + "".join(sorted(i + j)))] for j in "xyz"] for i in "xyz"]).transpose(2, 0, 1)
    return float(np.abs(np.einsum("nij,nij->n", np.linalg.inv(m("gt_")), m("At_"))).max())


def page(r, settings):
    def value(n, x):
        if n in PARTS:
            return f"{n} ({PARTS[n][1]}): x = {x:+.5g}, value {PARTS[n][2](settings, x):.6g}"
        order = f"time integration of {ORDER[kind(n)]} order"
        same = [m for m in r.get("forms", []) if kind(m) == kind(n)]
        if len(r["parts"]) == 2:
            return f"{order}, form not certain beside another setting" + ("" if n in FREE else f" (nearest: {', '.join(m.split(' ', 1)[1] for m in same)})")
        if n in FREE:
            return f"{order}, another form than the listed ones"
        return f"{order}, " + (f"form {n.split(' ', 1)[1]}, or one that does the same" if len(same) < 2 else "form not told apart: " + ", ".join(m.split(" ", 1)[1] for m in same) + ", or one like them")

    out = [f"ANSWER  {r['answer']}" + (f": {r['text']}" if r.get("text") else "")]
    out += [f"        {value(n, x)}" for n, x in r.get("parts", {}).items()]
    if r.get("hint"):
        out += [f"HINT    further, smaller, not counted in the answer: {value(n, x) if n in PARTS else 'time integration of ' + ORDER[kind(n)] + ' order, form not certain'}" for n, x in r["hint"]["parts"].items()] + [f"        with this {100 * r['hint']['mean']:.2g} % is left"]
    if "hidden" in r:
        out += ["Could be there unnoticed, |x| up to: " + "; ".join(f"{n} {v:.2g}" if n in PARTS else f"{n} {'yes' if v >= 1 else 'no'}" for n, v in r["hidden"].items())]
    if "largest" in r:
        out += ["", f"Largest difference {r['largest']:.3g} of the field's size; A against Roemer {r['gap']:.3g}; trace of At in A {r['trace']:.1e}, so Roemer's is {'taken out after every step' if r['trace'] < 1e-14 else 'left'}",
                f"Fields above rounding: {', '.join(r['live']) or 'none'}"]
    if "least" in r:
        out += ["What would have been seen, |x| above: " + "; ".join(f"{n} {v:.1g}" for n, v in r["least"].items())]
    for title, k in (("One part", "ones"), ("An unlisted method in time", "frees"), ("Two parts", "twos"), ("One part and an unlisted method in time", "free_twos")):
        if r.get(k):
            out += [f"{title}, what is left (mean, largest):"] + [f"  {100 * q['mean']:7.3g} % {100 * q['worst']:7.3g} %  " + ", ".join(f"{n} {x:+.4g}" if n in PARTS else n for n, x in q["parts"].items()) for q in r[k]]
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
