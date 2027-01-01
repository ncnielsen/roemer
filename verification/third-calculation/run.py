"""Reads a state and writes rates, the Hamiltonian constraint or steps, in the
form that one-step/INTERFACE.md fixes. `python3 run.py --help`; examples are in
README.md."""
import argparse
import os
import pickle
import time
from dataclasses import asdict

import h5py
import numpy as np

import boxes as bx
import equations as eq
import fast


def say(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


# --------------------------------------------------------------------- files
def box_names(fh, wanted=None):
    have = sorted((int(n[3:]) for n in fh if n.startswith("box")))
    if wanted:
        a, b = (wanted.split(":") + [wanted])[:2] if ":" in wanted else (wanted,) * 2
        have = [k for k in have if int(a) <= k <= int(b)]
    return have


def read_fields(group, variable):
    first = group[variable]
    F = np.empty((eq.NF,) + first.shape)
    for n, name in enumerate(eq.NAMES):
        F[n] = group[variable if n == eq.CONF else name][...]
    return F


class Writer:
    """Writes under another name and renames when complete."""

    def __init__(self, path):
        self.path = path

    def __enter__(self):
        os.makedirs(os.path.dirname(os.path.abspath(self.path)), exist_ok=True)
        self.fh = h5py.File(self.path + ".part", "w")
        return self.fh

    def __exit__(self, kind, *rest):
        self.fh.close()
        if kind is None:
            os.replace(self.path + ".part", self.path)
            say("written", self.path)


def describe(group, like):
    for c in "xyz":
        group[c] = like[c][...]
    for a in ("h", "dt"):
        group.attrs[a] = like.attrs[a]


def onto(values, r, half):
    """Values at |i| <= r on the points |i| <= half, NaN where there are none."""
    out = np.full((2 * half + 1,) * 3, np.nan)
    m = min(r, half)
    bx.middle(out[None], m)[0] = bx.middle(values[None], m)[0]
    return out


def write_fields(group, F, variable, half):
    c = F.shape[-1] // 2
    conf = F[eq.CONF]
    with np.errstate(all="ignore"):
        phi = conf if variable == "phi" else -0.25 * np.log(conf)
        chi = conf if variable == "chi" else np.exp(-4.0 * conf)
    group["phi"], group["chi"] = onto(phi, c, half), onto(chi, c, half)
    for n in range(1, eq.NF):
        group[eq.NAMES[n]] = onto(F[n], c, half)


# --------------------------------------------------------------------- rates
def rates(a, opt):
    terms = fast.term_list(opt.variable)
    with h5py.File(a.state, "r") as fh, \
            Writer(os.path.join(a.out, "rates_%s.h5" % opt.variable)) as w:
        w.attrs["way"] = ("variable %s; inverse metric divided by the "
                          "determinant: %s; trace of the second derivatives of "
                          "the lapse: %s" % (opt.variable, opt.divide,
                                             opt.lapse_trace))
        w.attrs["time"] = fh.attrs.get("time", 0.0)
        for k in box_names(fh, a.boxes):
            g = fh["box%d" % k]
            F, h = read_fields(g, opt.variable), float(g.attrs["h"])
            c = F.shape[-1] // 2
            r = c - fast.RADIUS
            start = time.time()
            V = fast.evaluate("terms", F, fast.RADIUS, 2 * c + 1 - fast.RADIUS,
                              h, opt.variable, opt.divide, opt.eps, opt.eta,
                              lapse_trace=opt.lapse_trace)
            total = [None] * eq.NF
            for (t, n), v in zip(terms, V):
                group = w.require_group("%s/box%d" % (t, k))
                if "x" not in group:
                    describe(group, g)
                name = opt.variable if n == eq.CONF else eq.NAMES[n]
                group[name] = onto(v, r, c)
                total[n] = v.copy() if total[n] is None else total[n] + v
            group = w.create_group("all/box%d" % k)
            describe(group, g)
            for n in range(eq.NF):
                name = opt.variable if n == eq.CONF else eq.NAMES[n]
                group[name] = onto(total[n], r, c)
            say("box", k, "rates with", opt.variable,
                "%.1f s" % (time.time() - start))


def constraint(a, opt):
    """Group `H`: the constraint. `hamiltonian_evolved` has the evolved
    connection functions in the Ricci tensor, `hamiltonian_metric` has those
    of the metric."""
    with h5py.File(a.state, "r") as fh, \
            Writer(a.to or os.path.join(a.out, "hamiltonian.h5")) as w:
        w.attrs["time"] = fh.attrs.get("time", 0.0)
        for k in box_names(fh, a.boxes):
            g = fh["box%d" % k]
            F = read_fields(g, opt.variable)
            c = F.shape[-1] // 2
            V = fast.evaluate("hamiltonian", F, 3, 2 * c - 2,
                              float(g.attrs["h"]), opt.variable, opt.divide)
            group = w.create_group("box%d" % k)
            describe(group, g)
            for name, v in zip(("hamiltonian_evolved", "hamiltonian_metric"), V):
                group[name] = onto(v, c - 3, c)


# --------------------------------------------------------------------- steps
def read_boxes(a, opt):
    """The boxes with the edges that the chosen way needs."""
    out, halves = [], []
    with h5py.File(a.state, "r") as fh:
        for k in box_names(fh, a.boxes):
            g = fh["box%d" % k]
            F = read_fields(g, opt.variable)
            E = (read_fields(g["earlier"], opt.variable)
                 if "earlier" in g and not a.without_earlier else None)
            c, own = F.shape[-1] // 2, a.own
            if own > c:
                raise SystemExit("box %d has only %d points beside its middle"
                                 % (k, c))
            h, dt = float(g.attrs["h"]), float(g.attrs["dt"])
            if abs(dt - opt.courant * h) > 1e-12 * h:
                say("note: box", k, "has dt / h =", dt / h)
            if out:
                full = own + opt.width
                known = own if a.refill_start else min(c, full)
                G = np.full((eq.NF,) + (2 * full + 1,) * 3, np.nan)
                bx.middle(G, known)[...] = bx.middle(F, known)
                if known < full:
                    say("box", k, "points", known + 1, "to", full,
                        "interpolated from the parent at the start")
                    need = bx.parent_reach(full, opt.points)
                    bx.fill_edges(G, bx.middle(out[-1].F, need), known,
                                  opt.points)
                F = G
            out.append(bx.Box(F, h, dt, own, E))
            halves.append((k, c))
            say("box", k, "h", h, "own points", 2 * own + 1, "with edges",
                F.shape[-1], "earlier values" if E is not None else
                "NO earlier values")
    return out, halves


def steps(a, opt):
    boxes, halves = read_boxes(a, opt)
    first = halves[0][0]
    way = a.way
    saved = os.path.join(a.work, "saved_%s.pickle" % way)
    done = {"own1": {}, "own2": {}, "coarse1": {}}
    what = set(a.what)

    def after_own(j, b):
        if b.steps == 1:
            done["own1"][j] = b.F.copy()
            if len(done["own1"]) == len(boxes) and "own1" in what:
                write("own1")

    def on_step(j, b):
        if j > 0 and b.steps == 2:
            done["own2"][j] = b.F.copy()
            if "own2" in what:
                write("own2")       # again with every box that arrives
        if j == 0:
            for m, q in enumerate(boxes):
                done["coarse1"][m] = q.F

    def write(name):
        label = name + "_" + way
        if first > 0 and name == "coarse1":
            label = "parent1_%s_from_box%d" % (way, first)
        elif first > 0:
            label += "_from_box%d" % first
        with h5py.File(a.state, "r") as fh, \
                Writer(os.path.join(a.out, label + ".h5")) as w:
            start = float(fh.attrs.get("time", 0.0))
            w.attrs["time"] = start
            w.attrs["way"] = describe_way(opt, nest)
            for j in sorted(done[name]):
                k, c = halves[j]
                g = w.create_group("box%d" % k)
                describe(g, fh["box%d" % k])
                count = {"own1": 1, "own2": 2}.get(name)
                passed = boxes[j].dt * count if count else boxes[0].dt
                g.attrs["time"] = start + passed
                write_fields(g, done[name][j], opt.variable, c)

    nest = bx.Nest(boxes, opt, on_step, after_own)
    if what == {"own1"}:
        # The first step of every box, the parent first: nothing else.
        for j in range(len(boxes)):
            start = time.time()
            nest.step(j, 0)
            say("box", halves[j][0], "one step: %.1f s" % (time.time() - start))
            after_own(j, boxes[j])
        return
    at, begun = 0, False
    if os.path.exists(saved) and not a.fresh:
        with open(saved, "rb") as fh:
            old = pickle.load(fh)
        if old["options"] != asdict(opt) or old["state"] != a.state \
                or old["halves"] != halves:
            raise SystemExit("%s belongs to another run; use --fresh" % saved)
        boxes[:] = old["boxes"]
        done.update(old["done"])
        nest.linear, at, begun = old["linear"], old["at"], True
        say("continued from piece", at)
    count = sum(1 for _ in nest.schedule())
    clock = {"saved": time.time(), "start": time.time()}

    def after(q):
        if time.time() - clock["saved"] > 60.0 * a.save_minutes:
            os.makedirs(a.work, exist_ok=True)
            with open(saved + ".part", "wb") as fh:
                pickle.dump(dict(options=asdict(opt), state=a.state, at=q + 1,
                                 halves=halves, boxes=boxes, done=done,
                                 linear=nest.linear), fh, protocol=4)
            os.replace(saved + ".part", saved)
            clock["saved"] = time.time()
            say("piece", q + 1, "of", count, "saved; %.0f s since the start"
                % (time.time() - clock["start"]))
    nest.advance(after, at)
    if "coarse1" in what:
        write("coarse1")
    for j, b in enumerate(boxes):
        own = bx.middle(b.F, b.own)
        good = int(np.isfinite(own).all(axis=0).sum())
        say("box", halves[j][0], "own points with a value: %d of %d"
            % (good, own[0].size), "" if j else
            "(the outer edge has no condition; valid for |i| <= %d)" % b.valid)
    if nest.linear:
        say("edges linear in time in the first step for want of earlier values:",
            ["box%d" % halves[j][0] for j in sorted(nest.linear)])
    if os.path.exists(saved) and (begun or at == 0):
        os.remove(saved)


def describe_way(o, nest):
    joined = ("three edge points filled after every stage" if o.edge == "stages"
              else "twelve edge points filled after every whole step")
    text = ("variable %s; %s; interpolation with %d points an axis; trace "
            "removed: %s; determinant set to 1 after a step: %s; inverse metric "
            "divided by the determinant: %s; trace of the second "
            "derivatives of the lapse: %s; parent layers left out of the "
            "copying: %d; edges filled again after the copying: %s; trace and "
            "determinant also at the edges: %s" % (
                o.variable, joined, o.points, o.trace, o.unit_det, o.divide, o.lapse_trace,
                o.leave_out, o.fill_again, o.edges_too))
    if nest.linear:
        text += "; in the first step linear in time for want of earlier values"
    return text


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("do", choices=["rates", "hamiltonian", "steps"])
    p.add_argument("state", help="common.h5, or any file in the form of a state")
    p.add_argument("--out", help="folder for the results; default: c beside it")
    p.add_argument("--to", help="hamiltonian: the file to write")
    p.add_argument("--boxes", help="one box, or first:last, both included")
    p.add_argument("--variable", choices=["chi", "phi"], default="chi")
    p.add_argument("--inverse", choices=["divided", "undivided"],
                   default="divided")
    p.add_argument("--lapse-trace", choices=["contracted", "reduced"],
                   default="contracted", help="rates and steps: the trace of "
                   "D_i D_j alpha contracted number by number, or with "
                   "g^ij g_ij = 3 put in by hand")
    p.add_argument("--eps", type=float, default=0.1)
    p.add_argument("--eta", type=float, default=1.0)
    g = p.add_argument_group("steps")
    g.add_argument("--way", help="name of the way: a, b, c ...")
    g.add_argument("--what", nargs="+", default=["own1", "own2", "coarse1"],
                   choices=["own1", "own2", "coarse1"])
    g.add_argument("--own", type=int, help="points of a box of its own on each "
                   "side of the middle, edges not counted (32 for 65 points)")
    g.add_argument("--edge", choices=["stages", "shrink"], default="stages")
    g.add_argument("--trace", choices=["never", "stage", "step"],
                   default="never")
    g.add_argument("--unit-det", action="store_true")
    g.add_argument("--edges-too", action="store_true")
    g.add_argument("--points", type=int, choices=[4, 6], default=4)
    g.add_argument("--leave-out", type=int, default=0)
    g.add_argument("--fill-again", action="store_true")
    g.add_argument("--refill-start", action="store_true",
                   help="edges from the parent at the start, not from the file")
    g.add_argument("--without-earlier", action="store_true",
                   help="do as if the file had no earlier values")
    g.add_argument("--save-minutes", type=float, default=10.0)
    g.add_argument("--work", default=os.path.expanduser("~/scratch/thirdcalc"),
                   help="folder for the saved state of a long run")
    g.add_argument("--fresh", action="store_true", help="ignore a saved state")
    p.add_argument("--numpy", action="store_true", help="do not use numba")
    a = p.parse_args(argv)
    a.state = os.path.abspath(a.state)
    a.out = a.out or os.path.join(os.path.dirname(a.state), "c")
    opt = bx.Options(variable=a.variable, edge=a.edge, trace=a.trace,
                     unit_det=a.unit_det, edges_too=a.edges_too,
                     divide=a.inverse == "divided",
                     lapse_trace=a.lapse_trace, points=a.points,
                     leave_out=a.leave_out, fill_again=a.fill_again, eps=a.eps,
                     eta=a.eta, use_numba=False if a.numpy else None)
    if a.do == "steps" and not (a.way and a.own):
        p.error("steps needs --way and --own")
    {"rates": rates, "hamiltonian": constraint, "steps": steps}[a.do](a, opt)


if __name__ == "__main__":
    main()
