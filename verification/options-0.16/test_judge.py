#!/usr/bin/env python3
"""Tests of judge.py on invented data: python3 -m unittest test_judge.py (numpy only)."""
import contextlib, io, json, math, os, tempfile, unittest
from unittest import mock
import numpy as np
import judge as J

FILE = """format = 3
[grid]
spacing = 2.0
[initial_data]
kind = "punctures"
[evolution]
{keys}t_end = 250.0
[[observe]]
kind = "track"
every = 1.0
"""
WEIGHT = 'dissipation_weight = "sqrt-chi"\n'

def text(keys="", **replace):
    t = FILE.format(keys=keys)
    for a, b in replace.values(): assert a in t; t = t.replace(a, b)
    return t

def r1_run(name="a", keys="", mass=0.95058, chi=0.68744, at=202.7, h=2e-4, **attrs):
    t = np.arange(0.0, 251.0); H = np.where(t >= 162, 1.0, np.nan); w = np.exp(-((t - at) / 20) ** 2)
    s = {"track": {"t": t}, "horizon_2": {"t": t, "M_H": H}, "horizon_3": {"t": t, "M_H": H * mass * J.M, "chi": H * chi, "J_akv": H * 0.63366},
         "waves": {"t": t, "r30_l2m2_re": w, "r30_l2m2_im": 0 * w}, "constraints": {"t": t[::10], "H_rms": 0 * t[::10] + h}}
    return J.Run(name, {"version": "0.15.0", "git_commit": "71238d3d7af9", "run_file": text(keys), "result": "completed to t = 250"} | attrs, s)

def star_run(name, loss, floor=None, keys="", h=1e-5, t_end=100.0, result=None):
    t = np.arange(0.0, t_end + 1, 10.0); n = len(t) - 1; f = text(keys, k=('"punctures"', '"tov"'))
    s = {"fluid": {"t": t, "rest_mass": 1.5 - loss * t / t[-1]}, "constraints": {"t": t, "H_rms": 0 * t + h}}
    if floor is not None: s["fluid_interventions"] = {"t": t[1:], "floor_mass": np.full(n, -floor / n), "outflow": np.full(n, (loss - floor) / n)}
    return J.Run(name, {"version": "0.15.0", "git_commit": "71238d3d7af9", "run_file": f, "result": result or f"completed to t = {t_end:g}"}, s)

def quiet(f, *a, **k):
    o = io.StringIO()
    with contextlib.redirect_stdout(o): r = f(*a, **k)
    return r, o.getvalue()

class Rows(unittest.TestCase):
    def v(self, expected, got): self.assertEqual(expected, got[0], got[1])

    def test_error(self):
        e = lambda d, o, fluid=False, **k: J.error(d, o, fluid, **({"scatter": 0.01} | k))
        self.v(J.HELPS, e(3.0, 2.0)); self.v(J.WORSE, e(2.0, 3.0)); self.v(J.SLIGHTLY, e(2.0, 2.4)); self.v(J.NEITHER, e(2.0, 2.3)); self.v(J.NEITHER, e(2.0, 1.5))
        self.v(J.SMALL, e(0.001, 0.009)); self.v(J.OPEN, e(2.0, 3.0, scatter=None))
        self.v(J.WORSE, e(2.0, 2.5, True)); self.v(J.SLIGHTLY, e(2.0, 2.2, True)); self.v(J.NEITHER, e(2.0, 2.1, True)); self.v(J.NEITHER, e(3.0, 2.2, True))
        with self.assertRaises(ValueError): e(1.0, math.nan)

    def test_error_on_two_grids(self):
        e = lambda d, o, c: J.error(d, o, False, 0.01, coarse=c)
        self.v(J.WORSE, e(2.0, 3.0, (8.0, 8.0))); self.v(J.OPEN, e(2.0, 3.0, (8.0, 4.0))); self.v(J.OPEN, e(3.0, 2.0, (4.0, 8.0)))
        self.v(J.SLIGHTLY, e(2.0, 2.6, (8.0, 10.0))); self.v(J.NEITHER, e(2.0, 2.6, (8.0, 8.0)))

    def test_mark(self):
        e = lambda d, o, s=0.01: J.error(d, o, False, s, ref=1.0, mark=0.1)
        self.v(J.WORSE, e(1.09, 1.12)); self.v(J.HELPS, e(1.12, 1.09)); self.v(J.NEAR, e(1.098, 1.102)); self.v(J.NEAR, e(1.102, 1.098)); self.v(J.NEAR, e(1.09, 1.12, 0.05))
        self.v(J.NEAR, J.error(0.95058, 0.95100, False, 0.0007, 0.95161, 0.0007))       # R1's mass at M/32

    def test_order(self):
        self.v(J.WORSE, J.order(3.9, 3.4, 3.5, 1.0, 0.1)); self.v(J.WORSE, J.order(4.5, 4.0, 3.5, 1.0, 1.0)); self.v(J.REPORT, J.order(4.5, 4.0, 3.5, 1.0, 0.9))
        got = J.order(4.79, 4.33, 3.5, 3.0, 1.0); self.v(J.REPORT, got); self.assertIn("10.9 times finer", got[1]); self.v(J.REPORT, J.order(3.0, 2.8, 3.5, 1.0, 1.1))

    def test_constraint(self):
        self.v(J.HELPS, J.constraint(3.0, 2.0, False)); self.v(J.WORSE, J.constraint(2.0, 3.0, False)); self.v(J.SLIGHTLY, J.constraint(1.0, 1.3, False)); self.v(J.WORSE, J.constraint(1.0, 1.3, True))
        self.v(J.OPEN, J.constraint(1.0, 1.0, True, 2.12)); self.v(J.NEITHER, J.constraint(1.0, 1.0, True, 2.12, final=True)); self.v(J.NEITHER, J.constraint(0.0, 0.0, False))

    def test_end(self):
        self.v(J.WORSE, J.end(True, False, 100, 99)); self.v(J.HELPS, J.end(False, False, 14, 37)); self.v(J.WORSE, J.end(False, False, 100, 90)); self.v(J.NEITHER, J.end(False, False, 100, 95))
        self.v(J.HELPS, J.end(False, True, 80, 100)); self.v(J.NEITHER, J.end(False, True, 95, 100)); self.v(J.NEITHER, J.end(True, True, 100, 100))

    def test_conserved(self):
        c = lambda d, o, fluid=True, **k: J.conserved(d, o, 1.5, fluid, **k)
        self.v(J.WORSE, c(-1e-3, -1.25e-3)); self.v(J.SLIGHTLY, c(-1e-3, -1.25e-3, False)); self.v(J.NEITHER, c(-1e-3, -1.15e-3, False)); self.v(J.SLIGHTLY, c(-1e-3, -1.15e-3)); self.v(J.HELPS, c(-3e-3, 2e-3)); self.v(J.SMALL, c(-1e-5, -1e-4))
        self.v(J.SMALL, c(-1e-3, -2e-3, mark=0.03)); self.v(J.WORSE, c(-1e-3, -2e-3, mark=0.02))
        self.v(J.OPEN, c(-1e-3, -2e-3, floor=(-1e-3, -2e-3))); self.v(J.WORSE, c(-1e-3, -2e-3, floor=(-1e-3, -1e-3)))

    def test_waves(self):
        self.v(J.HELPS, J.mismatch(6e-3, 3e-3)); self.v(J.WORSE, J.mismatch(3.5e-3, 6e-3)); self.v(J.SMALL, J.mismatch(1e-4, 1.9e-4)); self.v(J.NEAR, J.mismatch(9.5e-4, 1.04e-3)); self.v(J.WORSE, J.mismatch(8.5e-4, 1.1e-3)); self.v(J.SLIGHTLY, J.mismatch(3e-3, 4e-3))
        self.v(J.WORSE, J.peak(200.71, 200.28, 201.06)); self.v(J.NEAR, J.peak(200.71, 200.60, 201.06)); self.v(J.SMALL, J.peak(200.71, 200.75, 201.06)); self.v(J.WORSE, J.peak(200.06, 199.63, 201.06)); self.v(J.SLIGHTLY, J.peak(199.56, 199.15, 201.06)); self.v(J.HELPS, J.peak(200.5, 200.95, 201.06))

    def test_movement_merger_cost(self):
        self.v(J.HELPS, J.movement(0.18, 0.004)); self.v(J.WORSE, J.movement(0.004, 0.06)); self.v(J.NEITHER, J.movement(0.2, 0.1))
        self.v(J.AUTHOR, J.merger_time(7.50, 7.77)); self.v(J.AUTHOR, J.merger_time(7.77, 7.50)); self.v(J.REPORT, J.merger_time(7.50, 7.70))
        self.v(J.AUTHOR, J.cost(100, 106, "s")); self.v(J.REPORT, J.cost(100, 104, "s"))

class Pairs(unittest.TestCase):
    def refused(self, words, a, b, keys=("dissipation_weight",)):
        with self.assertRaises(J.Refused) as e: J.comparable(a, b, list(keys))
        self.assertIn(words, str(e.exception))

    def test_a_good_pair(self):
        self.assertIn("only", J.comparable(r1_run(), r1_run(keys=WEIGHT), ["dissipation_weight"]))
        J.comparable(r1_run(keys='ricci_gamma = "evolved"\n'), r1_run(keys="# a remark\n" + WEIGHT), ["dissipation_weight"])          # a default written out is no difference
        J.comparable(r1_run(), r1_run(keys=WEIGHT, git_commit="71238d3d"), ["dissipation_weight"])                                    # the same commit, written shorter
        J.comparable(r1_run(), r1_run(keys=WEIGHT, resumed_by="version 0.15.0 (git 71238d3d7af9) at 2026-12-25 01:00:00 UTC from t = 3"), ["dissipation_weight"])
        J.comparable(r1_run(), r1_run(keys=WEIGHT + "impose_algebraic_constraints = true\n"), ["dissipation_weight", "impose_algebraic_constraints"])

    def test_programs(self):
        b = lambda **k: r1_run("b", WEIGHT, **k)
        self.refused("two programs", r1_run(), b(git_commit="ad15443e0000")); self.refused("two programs", r1_run(), b(version="0.15.1"))
        for c in ("unknown", "71238d3d7af9-modified", ""): self.refused("not known", r1_run(), b(git_commit=c))
        self.refused("resumed by another", r1_run(), b(resumed_by="version 0.15.0 (git ad15443e0000) at 2026 from t = 3")); self.refused("cannot be read", r1_run(), b(resumed_by="somebody"))

    def test_run_files(self):
        a, b = r1_run(), r1_run(keys=WEIGHT)
        def other(**k): r = r1_run("b"); r.attrs["run_file"] = text(WEIGHT, **k); return r
        self.refused("grid.spacing too", a, other(k=("spacing = 2.0", "spacing = 1.5"))); self.refused("observe.0.every too", a, other(k=("every = 1.0", "every = 2.0")))
        self.refused("do not differ", a, a); self.refused("too", a, b, ["ricci_gamma"]); self.refused("must have the default", b, a)
        self.refused("impose_algebraic_constraints too", a, r1_run(keys=WEIGHT + "impose_algebraic_constraints = true\n"))
        self.refused("do not differ in ricci_gamma", a, b, ["dissipation_weight", "ricci_gamma"]); self.refused("once", a, b, [])

    def test_unfinished_and_branched(self):
        a = r1_run(); self.refused("not at its end", a, r1_run(keys=WEIGHT, result="")); self.refused("branch", a, r1_run(keys=WEIGHT, branch_from="x"))
        c = r1_run(keys=WEIGHT); del c.attrs["run_file"]; self.refused("no run file", a, c)

    def test_fluid(self):
        self.assertFalse(J.has_fluid(text())); self.assertTrue(J.has_fluid(text(k=('"punctures"', '"tov"')))); self.assertTrue(J.has_fluid(text(k=('"punctures"', '"curvature_perturbation"')))); self.assertFalse(J.has_fluid(text(k=('"punctures"', '"boson_star"'))))

class Whole(unittest.TestCase):
    def r1(self, b, mism=(3.5e-3, 3.4e-3)):
        T = J.Table(False); quiet(J.r1, r1_run(), b, T, mism); return {r[1].split(" ")[0]: r[2] for r in T.rows}, quiet(T.sum_up)[0]

    def test_r1(self):
        v, s = self.r1(r1_run(keys=WEIGHT)); self.assertEqual(J.SMALL, v["M_H/M"]); self.assertEqual(J.NEITHER, v["constraints.H_rms"]); self.assertIn("does not speak against", s)
        v, s = self.r1(r1_run(keys=WEIGHT, h=3e-4)); self.assertEqual(J.WORSE, v["constraints.H_rms"]); self.assertIn("cannot become the code", s)
        v, s = self.r1(r1_run(keys=WEIGHT, mass=0.95095)); self.assertEqual(J.NEAR, v["M_H/M"]); self.assertIn("not decided", s)
        v, _ = self.r1(r1_run(keys=WEIGHT, mass=0.9515)); self.assertEqual(J.HELPS, v["M_H/M"])
        v, _ = self.r1(r1_run(keys=WEIGHT, at=202.1)); self.assertEqual(J.WORSE, v["peak"])
        _, s = self.r1(r1_run(keys=WEIGHT), None); self.assertIn("not decided", s)
        v, _ = self.r1(r1_run(keys=WEIGHT, result="failed at t = 170: not finite")); self.assertEqual({"end": J.WORSE}, v)

    def test_star_and_the_path_of_its_loss(self):
        def rows(a, b): T = J.Table(True); quiet(J.kept, a, b, T, 0, 100); return [r[2] for r in T.rows]
        a = star_run("a", 1e-3, 1e-3)
        self.assertEqual([J.REPORT, J.OPEN], rows(a, star_run("b", 2e-3, 2e-3))); self.assertEqual([J.REPORT, J.WORSE], rows(a, star_run("b", 2e-3, 1e-3))); self.assertEqual([J.WORSE], rows(star_run("a", 1e-3), star_run("b", 2e-3)))

    def test_command(self):
        runs = {"a.h5": star_run("a", 1e-5), "b.h5": star_run("b", 1e-5, keys=WEIGHT, h=1.3e-5), "c.h5": star_run("c", 1e-5, keys=WEIGHT, result="failed at t = 45: not finite", t_end=40.0)}
        go = lambda *a: quiet(J.main, list(a) + ["--key", "dissipation_weight"])
        with mock.patch.object(J, "read", lambda p: runs[p]):
            code, out = go("run", "a.h5", "b.h5"); self.assertEqual(0, code); self.assertIn("from 1.25 on", out); self.assertIn("CLEARLY WORSE      constraint", out); self.assertIn("too small to count", out)
            code, out = go("run", "a.h5", "c.h5", "--merger-ms", "7.5", "7.8"); self.assertIn("ended by itself at 45", out); self.assertIn("TO THE AUTHOR", out)
            code, out = go("run", "b.h5", "a.h5"); self.assertEqual(2, code); self.assertIn("REFUSED", out)

    def test_values(self):
        v = {"key": "dissipation_weight", "fluid": False, "default": {"program": "0.15.0 71238d3d", "settings": "test = 'gauge-wave-0.1'\nrho = 4"}, "option": {"program": "0.15.0 71238d3d", "settings": "test = 'gauge-wave-0.1'\nrho = 4\n[evolution]\ndissipation_weight = 'sqrt-chi'"},
             "rows": [{"kind": "error", "what": "phase", "d": 1.0, "o": 0.5, "scatter": 0.1}, {"kind": "order", "what": "order", "d": 4.0, "o": 3.9, "mark": 3.5, "error_d": 1.0, "error_o": 0.5}]}
        def run():
            with tempfile.TemporaryDirectory() as d:
                p = os.path.join(d, "v.json"); open(p, "w").write(json.dumps(v)); return quiet(J.main, ["values", p])
        code, out = run(); self.assertEqual(0, code); self.assertIn("speaks for the option", out)
        v["option"]["settings"] = v["option"]["settings"].replace("rho = 4", "rho = 2"); self.assertEqual(2, run()[0])

if __name__ == "__main__": unittest.main()
