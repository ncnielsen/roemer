"""Tests of judge.py and make_runs.py on made-up data with known answers: python3 test_judge.py (no output of the solver is read)."""
import contextlib
import io
import json
import math
import os
import re
import sys
import tempfile
import unittest

import h5py
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import judge as j  # noqa: E402
import make_runs  # noqa: E402
import tov  # noqa: E402


def said(f, *a, **k):
    with contextlib.redirect_stdout(io.StringIO()) as out:
        code = f(*a, **k)
    return code, out.getvalue()


def after(t, start):
    """0 until `start`, then rising to 1."""
    return np.where(t > start, 1 - np.exp(-(t - start)), 0.0)


def write_star(folder, problem, name, every, t_end, error, start, result="completed to the end"):
    """A central density 1e-3 (1 + `error` × a rise that begins at `start`)."""
    os.makedirs(os.path.join(folder, problem), exist_ok=True)
    t = np.arange(0, t_end + 1e-9, every)
    with h5py.File(os.path.join(folder, problem, name + ".h5"), "w") as f:
        f.attrs["result"] = result
        f["fluid/t"], f["fluid/rho_c"], f["fluid/rest_mass"] = t, 1e-3 * (1 + error * after(t, start)), 1.5 + 1.5 * error * after(t, start)


def star(folder, problem, law, early=0.0):
    """Every run of a star's problem; the error is law(kind, edge) and arrives with light, `early` of it at once."""
    fine, points, levels, far = j.grid_of(problem)
    every = make_runs.PROBLEMS[problem]["every"]
    write_star(folder, problem, "far", every, 104.0, 0.0, 0.0)
    for kind in j.KINDS:
        for l in levels:
            e = j.edge_of(problem, l)
            write_star(folder, problem, f"{kind}_{e:g}", every, 2.2 * e, law(kind, e), 0.0 if early else e)


class Rules(unittest.TestCase):
    def test_a_power_is_found_kept_and_tested_blind(self):
        for wrong, code, missing in ((1.0, 0, None), (3.0, 1, "D4"), (0.03, 1, "D5")):
            with tempfile.TemporaryDirectory() as d:
                m, blind_m = tov.star(100.0, 2.0, 1.28e-3)[0], tov.star(100.0, 2.0, 2e-3)[0]
                star(d, "star", lambda k, e: 5.0 * (m / e) ** 3)
                got, out = said(j.fit, d, "star", True, d)
                self.assertEqual(got, 0, out)
                with open(os.path.join(d, "rule_star.json")) as f:
                    kept = json.load(f)["central density, rate"]
                self.assertAlmostEqual(kept["p"], 3.0, places=2)
                self.assertAlmostEqual(kept["a"], 5.0, delta=0.05)
                star(d, "blind-star", lambda k, e: wrong * 5.0 * (blind_m / e) ** 3)
                got, out = said(j.blind, d, "blind-star", "star", d)
                self.assertEqual(got, code, out)
                self.assertEqual({x for x in ("D4", "D5") if f"MISSED   {x}" in out}, {missing} - {None}, out)
                with self.assertRaises(FileExistsError):    # a kept rule is not written over
                    said(j.fit, d, "star", True, d)

    def test_no_rule_without_a_power_or_without_a_fall(self):
        for law, what in ((lambda k, e: {12: 1e-2, 24: 9e-6, 48: 4e-6}[e], "D3"), (lambda k, e: 1e-3 * (1 + 1 / e), "D2")):
            with tempfile.TemporaryDirectory() as d:
                star(d, "star", law)
                got, out = said(j.fit, d, "star", True, d)
                self.assertEqual(got, 1)
                self.assertIn(f"MISSED   {what} central density, rate", out)
                with open(os.path.join(d, "rule_star.json")) as f:
                    self.assertFalse(json.load(f)["central density, rate"]["rule"])
                star(d, "blind-star", law=lambda k, e: 1.0)
                got, out = said(j.blind, d, "blind-star", "star", d)
                self.assertIn("no rule was kept", out)
                self.assertNotIn("D4", out)

    def test_a_difference_before_the_first_signal_is_a_miss(self):
        with tempfile.TemporaryDirectory() as d:
            star(d, "star", lambda k, e: 5.0 * e ** -3, early=1.0)
            out = said(j.fit, d, "star")[1]
            self.assertIn("MISSED   D1 central density, rate, edge 24", out)
            self.assertNotIn("D1 rest mass", out)
            star(d, "star", lambda k, e: 5.0 * e ** -3)
            out = said(j.fit, d, "star")[1]
            self.assertNotIn("MISSED   D1", out)
            self.assertIn("a hundredth is passed at 28 = 1.17 edges", out)

    def test_the_times_of_the_first_signal(self):
        # 24, less two cells of 2, by the lapse
        self.assertAlmostEqual(j.first_signal("star", 2, 0.0), 20 / math.sqrt(2))
        self.assertAlmostEqual(j.first_signal("hole", 4, 1.0), (12 - 2 - 1) / math.sqrt(2))

    def test_what_is_not_there_is_said(self):
        with tempfile.TemporaryDirectory() as d:
            self.assertEqual(said(j.main, ["fit", d, "star"])[0], 2)
            star(d, "star", lambda k, e: e ** -2.0)
            write_star(d, "star", "rate_24", 4.0, 20.0, 0.1, 5.0, result="stopped by a signal")
            code, out = said(j.main, ["fit", d, "star"])
            self.assertEqual(code, 2)
            self.assertIn("has not run to its end (stopped by a signal)", out)
            code, out = said(j.main, ["blind", d, "blind-star", "nothing"])
            self.assertEqual(code, 2)
            self.assertIn("kept before the blind case is read", out)
        self.assertEqual(said(j.main, [])[0], 2)


class Kinds(unittest.TestCase):
    def test_a_hole(self):
        with tempfile.TemporaryDirectory() as d:
            os.makedirs(os.path.join(d, "hole"))
            for name, e in [("far", 0)] + [(f"{k}_{e:g}", e) for k in j.KINDS for e in (6, 12)]:
                t = np.arange(0, 26.1, 2.0)
                error = after(t, e) / e ** 2 if e else 0 * t
                with h5py.File(os.path.join(d, "hole", name + ".h5"), "w") as f:
                    f.attrs["result"] = "completed to the end"
                    f["horizon/t"], f["horizon/M_irr"], f["horizon/M_H"] = t, 2.0 * (1 + error), 0 * t + 2.0
                    f["constraints/t"], f["constraints/H_rms"] = t, 1e-3 * (1 + 10 * error)
            m = j.measure("hole", d)
            self.assertEqual(j.unit("hole", d), 2.0)
            six, twelve = m["irreducible mass", "rate"]
            self.assertAlmostEqual(six[2], (1 - math.exp(-6)) / 36)
            self.assertAlmostEqual(m["constraint", "cubed"][1][2], 10 * twelve[2])
            code, out = said(j.fit, d, "hole")
            self.assertEqual(code, 0, out)
            self.assertIn("not judged, 2 edges", out)

    def test_a_wave(self):
        with tempfile.TemporaryDirectory() as d:
            os.makedirs(os.path.join(d, "wave"))

            def wave(name, error, start, end="end\n"):
                t = np.arange(0, 34.7, 8 / 3)
                with open(os.path.join(d, "wave", name + ".csv"), "w") as f:
                    for x, e in zip(t, error * after(t, start)):
                        f.write(",".join(repr(float(v)) for v in (x, np.exp(-x) + e, np.exp(-x) - e)) + "\n")
                    f.write(end)
            wave("far", 0.0, 0.0)
            for k in j.KINDS:
                for e in (4, 8, 16):
                    wave(f"{k}_{e}", 3.0 * e ** -2.0, e)
            code, out = said(j.fit, d, "wave", True, d)
            self.assertEqual(code, 0, out)
            with open(os.path.join(d, "rule_wave.json")) as f:
                self.assertAlmostEqual(json.load(f)["wave at r = 2, rate"]["p"], 2.0, delta=0.15)
            wave("far", math.nan, 20.0)
            os.remove(os.path.join(d, "rule_wave.json"))
            code, out = said(j.main, ["fit", d, "wave", "--write"])
            self.assertEqual(code, 2)
            self.assertIn("far: wave at r = 2 is no number from t = ", out)
            wave("far", 0.0, 0.0)
            wave("rate_8", 0.1, 8, end="")
            self.assertEqual(said(j.main, ["fit", d, "wave"])[0], 2)


class RunFiles(unittest.TestCase):
    def test_only_the_coarser_levels_and_the_edge_differ(self):
        import tomllib
        for problem, p in make_runs.PROBLEMS.items():
            files = {n: tomllib.loads(t) for q, n, t in make_runs.files() if q == problem}
            far = files.pop("far")
            for name, f in files.items():
                fine = [x["grid"]["spacing"] / 2 ** (x["grid"]["levels"] - 1) for x in (f, far)]
                self.assertAlmostEqual(fine[0], fine[1])
                self.assertEqual(f["grid"]["points"], far["grid"]["points"])
                for key in ("initial_data", "gauge", "fluid"):
                    self.assertEqual(f.get(key), far.get(key))
                same = [{k: v for k, v in x["evolution"].items() if k != "t_end"} for x in (f, far)]
                self.assertEqual(*same)
                self.assertLessEqual(f["evolution"]["t_end"], j.WINDOW * j.edge_of(problem, f["grid"]["levels"]) + 1e-9)
                # the level of the constraints is the same box
                level = [[x["grid"]["levels"] - o["level"] for o in x["observe"] if "level" in o] for x in (f, far)]
                self.assertEqual(*level)

    def test_nothing_of_the_far_edge_arrives(self):
        for problem, p in make_runs.PROBLEMS.items():
            farthest = max((0.0, p.get("r_out", 0.0)) + p.get("waves", ()))
            self.assertLess(p["far"][1], j.first_signal(problem, p["far"][0], farthest), problem)
        for problem, end in (("wave", 34.7), ("blind-wave", 17.4)):
            self.assertLess(end, j.first_signal(problem, j.WAVES[problem]["far"], 2.0))

    def test_the_folder_holds_what_is_written(self):
        for problem, name, content in make_runs.files():
            with open(os.path.join(HERE, "runs", problem, name + ".toml")) as f:
                self.assertEqual(f.read(), content)

    def test_the_wave_program_has_the_grid_of_the_judge(self):
        with open(os.path.join(HERE, "..", "..", "solver", "examples", "outer_distance_wave.rs")) as f:
            source = f.read()
        number = lambda name: float(re.search(rf"const {name}: \w+ = ([\d.]+);", source).group(1))  # noqa: E731
        for w in j.WAVES.values():      # the shift's damping times the coarsest time step
            self.assertLessEqual(number("ETA") * number("COURANT") * j.WAVE_GRID["fine"] * 2 ** (w["far"] - 1), 2.0)
        self.assertEqual((number("POINTS"), number("RADIUS")), (j.WAVE_GRID["points"], j.WAVE_RADIUS))
        self.assertAlmostEqual(2 * number("HALF") / (number("POINTS") - 1), j.WAVE_GRID["fine"])

    def test_the_star(self):
        m, r = tov.star(100.0, 2.0, 1.28e-3)
        self.assertAlmostEqual(m, 1.400, places=3)
        self.assertAlmostEqual(r, 9.586, places=1)


if __name__ == "__main__":
    unittest.main()
