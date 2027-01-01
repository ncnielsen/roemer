#!/usr/bin/env python3
"""The judge of ../PLAN.md (decision D180). Written before any of its runs.

    python3 judge.py FOLDER [--form bare|kept|both]      (numpy, scipy, h5py)

FOLDER holds NAME.h5 (and NAME.log, and the planes NAME_fields.xmf) for the files of ../runs, and shocks.txt, the output of the two
shock studies. Each criterion is met, missed or not run; a test passes only if all of its criteria are met. A form is stopped where its
run did not reach its end. Exit status: 0 all four tests passed, 1 one is missed, 2 something has not run."""
import argparse
import math
import os
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
STAR, RADIUS = 1.4476, 8.13                                   # the unstable star's mass; the star at rest's isotropic radius
T_PUBLISHED, T_ENDS, T_SPREAD = 7.83, (7.78, 7.83, 7.88), 0.545  # ms; GR-Athena++ at 554 m is 7.285
ON_GRID = {"s48": 3.24663, "s64": 3.24801}                    # the two stars' rest mass on each grid
MAGNETISED, MERGER = {"h0375": 0.375, "h025": 0.25}, ("s48", "s64")


class Run:
    """One output. `state`: "absent", "stopped" or "completed"."""

    def __init__(self, folder, name):
        self.path, self.name, self.series = os.path.join(folder, name), name, {}
        log = self.path + ".log"
        self.log = open(log, errors="replace").read() if os.path.exists(log) else ""
        self.state, self.result = ("stopped", "no output") if self.log else ("absent", "")
        if os.path.exists(self.path + ".h5"):
            import h5py
            with h5py.File(self.path + ".h5", "r") as f:
                for s in ("fluid", "horizon", "magnetic", "constraints"):
                    if s in f:
                        self.series[s] = {c: f[s][c][:] for c in f[s]}
                r = f.attrs.get("result", "")
                self.result = r.decode() if isinstance(r, bytes) else str(r)
            self.state = "completed" if self.result.startswith("completed") else "stopped"

    def col(self, series, column):
        return self.series[series][column]


def horizon(r):
    """Largest |M_irr / M − 1| once less than 1 % of the rest mass is outside, and the largest change of the rest mass until the horizon."""
    m, out, t = r.col("horizon", "M_irr"), r.col("horizon", "rest_mass_outside"), r.col("horizon", "t")
    rest, tf = r.col("fluid", "rest_mass"), r.col("fluid", "t")
    found, late = np.isfinite(m), np.isfinite(m) & (out < 0.01 * rest[0])
    first = t[found][0] if found.any() else math.nan
    return {
        "mass": float(np.abs(m[late] / STAR - 1).max()) if late.any() else math.nan,
        "rest": float(np.abs(rest[tf <= first] / rest[0] - 1).max()) if found.any() else math.nan,
        "first": float(first),
    }


def outside(xmf):
    """Share of the magnetic energy farther than 1.2 radii from the centre, from the last xz plane: Σ b² |x| dA, finest level first."""
    sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "benchmarks", "tools"))
    from render_fields import read_xdmf
    _, blocks = read_xdmf(xmf)[-1]
    boxes, total, far = [], 0.0, 0.0
    for b in sorted(blocks, key=lambda b: -b.level):
        f, _ = b.plane("b2")
        x, z = (b.origin[k] + b.dx * np.arange(b.dims[k]) for k in (0, 2))
        Z, X = np.meshgrid(z, x, indexing="ij")
        free = np.isfinite(f)
        for x0, x1, z0, z1 in boxes:
            free &= ~((X >= x0) & (X <= x1) & (Z >= z0) & (Z <= z1))
        e = np.where(free, f, 0.0) * np.abs(X) * b.dx**2
        total, far = total + e.sum(), far + e[np.hypot(X, Z) > 1.2 * RADIUS].sum()
        boxes.append((x[0], x[-1], z[0], z[-1]))
    return float(far / total)


def magnetised(r, h):
    t, e = r.col("magnetic", "t"), r.col("magnetic", "E_mag")
    k = np.abs(t - 507) <= 51                                  # 2.5 ± 0.25 ms, the window of the older check
    rest, rho = r.col("fluid", "rest_mass"), r.col("fluid", "rho_c")
    d = {
        "loss": float(1 - e[k].mean() / e[0]),
        "div": float((r.col("magnetic", "divB_max") * h / r.col("magnetic", "B_max")).max()),
        "rest": float(np.abs(rest / rest[0] - 1).max()),
        "rho": float(np.abs(rho / rho[0] - 1).max()),
    }
    tf = r.col("fluid", "t")
    d["late"] = float((rho / rho[0] - 1)[np.abs(tf - 507) <= 51].mean())
    xmf = r.path + "_fields.xmf"
    d["outside"] = outside(xmf) if os.path.exists(xmf) else None
    return d


def merger(r, grid):
    sys.path.insert(0, os.path.join(HERE, "..", "..", "neutron-star-merger", "tools"))
    argv, sys.argv = sys.argv, sys.argv[:1]                    # the tool measures the files of its command line when imported
    from merger_marks import measure
    sys.argv = argv
    v = [measure(r.path + ".h5", e) for e in (2600.0, 2700.0, 2800.0)]
    t, rest = r.col("fluid", "t"), r.col("fluid", "rest_mass")
    tc, H = r.col("constraints", "t"), r.col("constraints", "H_rms")
    times = [float(x[0]) for x in v]
    return {
        "time": times[2], "moves": max(times) - min(times), "frequency": float(v[2][1]), "amplitude": float(v[2][2]),
        "rest": float(abs(rest[np.argmin(np.abs(t - 1600))] - rest[0]) / ON_GRID[grid]),
        "H": float(H[(tc >= 48) & (tc <= 1600)].mean()),
    }


def shocks(path):
    """{(problem, scheme, cells): {key: value}}"""
    out = {}
    if os.path.exists(path):
        for w in (line.split() for line in open(path)):
            # the test harness prints the test's own name before its first line
            if "SHOCK" in w:
                w = w[w.index("SHOCK"):]
                out.setdefault((w[1], w[2], int(w[3])), {})[w[4]] = float(w[5])
    return out


class Test:
    def __init__(self, title):
        self.title, self.rows = title, []

    def add(self, name, value, limit, text=""):
        """value ≤ limit; None: not run; not a number: missed."""
        met = None if value is None or limit is None else bool(value <= limit)
        self.rows.append((name, value, limit, met, text))

    def true(self, name, met, text=""):
        self.rows.append((name, None, None, met, text))

    def no_worse(self, name, value, other, factor=1.0, margin=0.0, free=0.0):
        """value ≤ max(free, factor × other + margin). `other` not a number: the run with the defaults stopped, so nothing is worse."""
        if other is not None and math.isnan(other):
            self.add(name + ", no worse", value, math.inf, "the defaults' run stopped")
        else:
            self.add(name + ", no worse", value, None if other is None else max(free, factor * other + margin), f"defaults {fmt(other)}")

    def word(self):
        m = [r[3] for r in self.rows]
        return "missed" if False in m else "not run" if None in m or not m else "passed"

    def print(self):
        print(f"\n{self.title}: {self.word().upper()}")
        for name, value, limit, met, text in self.rows:
            word = {True: "met", False: "MISSED", None: "not run"}[met]
            numbers = "" if limit is None and value is None else f"{fmt(value)} (at most {fmt(limit)})"
            print(f"  {word:8}{name:64}{numbers}{'  ' + text if text else ''}")


def fmt(x):
    return "-" if x is None else f"{x:.4g}"


def get(d, key):
    return None if d is None else d.get(key)


def read(run, measure, *a):
    """The numbers of a run: None if it is absent; every number is nan if it stopped."""
    if run.state == "absent":
        return None
    if run.state == "stopped":
        return dict.fromkeys(("mass", "rest", "first", "loss", "div", "rho", "late", "outside", "time", "moves", "frequency", "amplitude", "H"), math.nan)
    return measure(run, *a)


def ends(test, run):
    test.true(f"{run.name} reaches its end", {"absent": None, "stopped": False, "completed": True}[run.state], run.result if run.state == "stopped" else "")


def judge_shocks(folder):
    t, s = Test("Test 3, shocks"), shocks(os.path.join(folder, "shocks.txt"))
    at = lambda p, n, k, scheme="wenoz": get(s.get((p, scheme, n)), k)

    def value(p, n, k, scheme="wenoz"):
        return math.nan if at(p, n, "stopped", scheme) == 1 else at(p, n, k, scheme)
    for k, limit in (("velocity_error", 1e-3), ("pressure_error", 1e-3), ("shell_error", 0.05), ("contact_zones", 14)):
        t.add(f"blast wave 1, 400 cells, {k}", value("blast_1", 400, k), limit)
    for p in ("two_shocks", "two_rarefactions", "blast_1", "blast_2"):
        e = [value(p, n, "l1_rho") for n in (200, 400, 800)]
        t.no_worse(f"{p}, 400 cells, L1 of the density", e[1], value(p, 400, "l1_rho", "mc"), factor=1.10)
        t.true(f"{p}: the error falls from 200 to 400 to 800 cells", None if None in e else e[0] > e[1] > e[2], " ".join(map(fmt, e)))
    for p in ("balsara_1", "balsara_2"):
        for k, limit in (("p_total_error", 0.03), ("velocity_error", 0.05), ("by_error", 0.05), ("density_error", 0.05), ("divergence", 1e-12)):
            t.add(f"{p}, 800 cells, {k}", value(p, 800, k), limit)
    p = "balsara_3"
    for k in ("p_total_error", "velocity_error"):
        t.no_worse(f"{p}, 800 cells, {k}", value(p, 800, k), value(p, 800, k, "mc"), factor=1.10, free=0.05)
    a, b = (value(p, 800, "shell_peak", s) for s in ("wenoz", "mc"))
    t.no_worse(f"{p}, 800 cells, the shell's density missed by", None if a is None else abs(a - 1), None if b is None else abs(b - 1), factor=1.10, free=0.05)
    t.add(f"{p}, 800 cells, divergence", value(p, 800, "divergence"), 1e-12)
    return t


def judge_collapse(runs, form):
    t, d, c = Test("Test 2, the collapse to a black hole"), {}, {}
    for h in ("h025", "h0125"):
        a, b = runs(f"collapse_{h}_default"), runs(f"collapse_{h}_{form}")
        ends(t, b)
        d[h], c[h] = read(a, horizon), read(b, horizon)
        t.add(f"{h}: change of the rest mass until the horizon", get(c[h], "rest"), 5e-4)
        t.no_worse(f"{h}: change of the rest mass", get(c[h], "rest"), get(d[h], "rest"), margin=5e-5)
    t.add("h0125: horizon mass against the star's, farthest", get(c["h0125"], "mass"), 0.017)
    t.no_worse("h0125: horizon mass", get(c["h0125"], "mass"), get(d["h0125"], "mass"), margin=0.005)
    if form == "kept":
        r = runs("collapse_h025_kept_relative")
        ends(t, r)
        v = read(r, horizon)
        t.add("h025, atmosphere relative to the star: rest mass", get(v, "rest"), 5e-4)
        t.no_worse("h025, atmosphere relative: horizon mass", get(v, "mass"), get(c["h025"], "mass"), margin=0.005)
    return t, {"default": d, form: c}


def judge_magnetised(runs, form):
    t, d, c = Test("Test 4, a magnetised star at rest"), {}, {}
    for g, h in MAGNETISED.items():
        a, b = runs(f"magnetised_{g}_default"), runs(f"magnetised_{g}_{form}")
        ends(t, b)
        d[g], c[g] = read(a, magnetised, h), read(b, magnetised, h)
        t.add(f"{g}: divergence of the field, times h / B", get(c[g], "div"), 1e-12)
        t.add(f"{g}: share of the field's energy outside the star", get(c[g], "outside"), 1e-4)
        t.add(f"{g}: change of the rest mass", get(c[g], "rest"), 5e-4)
        t.no_worse(f"{g}: change of the rest mass", get(c[g], "rest"), get(d[g], "rest"), margin=5e-5)
        t.no_worse(f"{g}: size of the change of the magnetic energy", None if get(c[g], "loss") is None else abs(c[g]["loss"]), None if get(d[g], "loss") is None else abs(d[g]["loss"]), factor=1.05)
        t.no_worse(f"{g}: largest change of the central density", get(c[g], "rho"), get(d[g], "rho"), factor=1.05)
    a, b = (get(c[g], "loss") for g in ("h0375", "h025"))
    order = None if a is None or b is None else math.nan if not (a > 0 and b > 0) else math.log(a / b) / math.log(1.5)
    t.true("order of the loss of magnetic energy at least 1.5", None if order is None else order >= 1.5, fmt(order))
    a, b = (get(c[g], "rho") for g in ("h0375", "h025"))
    t.true("the central density changes less on the finer grid", None if a is None or b is None else b < a, f"{fmt(a)} {fmt(b)}")
    return t, {"default": d, form: c}


def judge_merger(runs, form):
    t, d, c = Test("Test 1, the merger of two neutron stars"), {}, {}
    for g in MERGER:
        a, b = runs(f"merger_{g}_default"), runs(f"merger_{g}_{form}")
        ends(t, b)
        d[g], c[g] = read(a, merger, g), read(b, merger, g)
        e = lambda v, ref: None if v is None else abs(v["time"] - ref)
        for ref in T_ENDS:
            t.no_worse(f"{g}: merger time against {ref} ms", e(c[g], ref), e(d[g], ref), margin=0.05)
        t.no_worse(f"{g}: Hamiltonian constraint, mean to t = 1600", get(c[g], "H"), get(d[g], "H"), factor=1.05)
        t.no_worse(f"{g}: change of the rest mass to t = 1600", get(c[g], "rest"), get(d[g], "rest"), margin=6e-5)
    v, w = c["s64"], d["s64"]
    t.add("s64: merger time against 7.83 ms", None if v is None else abs(v["time"] - T_PUBLISHED), T_SPREAD)
    t.add("s64: the time moves with the record's end by", get(v, "moves"), 0.05)
    a = get(v, "amplitude")
    t.true("s64: peak amplitude within 0.221 to 0.236", None if a is None else 0.221 <= a <= 0.236, fmt(a))
    f = lambda x: None if x is None else abs(x["frequency"] - 1340)
    t.no_worse("s64: frequency against 1340 Hz", f(v), f(w), margin=20.0)
    t.add("s64: change of the rest mass to t = 1600", get(v, "rest"), 6.1e-4)
    a, b = (None if c[g] is None else abs(c[g]["time"] - T_PUBLISHED) for g in MERGER)
    t.true("the error of the time falls, or is at most 0.10 ms on both", None if a is None or b is None else b < a or max(a, b) <= 0.10, f"{fmt(a)} {fmt(b)}")
    return t, {"default": d, form: c}


def told(run):
    """Counts, time and memory from the log: told, not judged."""
    g = lambda p: re.findall(p, run.log)
    number = lambda p: sum(int(x) for x in g(p))
    sec, mem = g(r"completed in (\d+) s"), g(r"memory of the card: (.*)")
    fell = number(r"since t = [\d.]+: (\d+) ghost cells fell back")
    reset = number(r"(\d+) failed recoveries reset")
    return f"{run.name}: {run.state}; {sec[-1] + ' s' if sec else 'time not known'}; ghost cells fallen back {fell}; recoveries reset {reset}; {mem[0] if mem else 'memory not in the log'}"


def judge(folder, form, show=True):
    cache = {}

    def runs(name):
        return cache.setdefault(name, Run(folder, name))
    tests, numbers = [judge_shocks(folder)], []
    for f in (judge_collapse, judge_magnetised, judge_merger):
        t, v = f(runs, form)
        tests.append(t)
        numbers.append(v)
    words = [t.word() for t in tests]
    word = "missed" if "missed" in words else "not run" if "not run" in words else "passed"
    if show:
        print(f"==== The form \"{form}\" ====")
        for t in tests:
            t.print()
        print("\nTold, not judged")
        for v in numbers:
            for who, grids in v.items():
                for g, x in grids.items():
                    if x:
                        print(f"  {who:8}{g:7}" + ", ".join(f"{k} {fmt(y)}" for k, y in x.items()))
        p = Run(folder, "magnetised_h0375_kept_positivity")
        if p.state != "absent":
            x = read(p, magnetised, 0.375)
            print("  kept with the positivity limiter, h0375 " + ", ".join(f"{k} {fmt(y)}" for k, y in x.items()))
            cache[p.name] = p
        for r in cache.values():
            if r.state != "absent":
                print("  " + told(r))
        print(f"\nD180 in the form \"{form}\": {word.upper()} (" + ", ".join(words) + ")\n")
    return word, tests


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("folder")
    ap.add_argument("--form", choices=("bare", "kept", "both"), default="both")
    a = ap.parse_args()
    words = [judge(a.folder, f)[0] for f in (("bare", "kept") if a.form == "both" else (a.form,))]
    sys.exit(0 if "passed" in words else 2 if "not run" in words else 1)
