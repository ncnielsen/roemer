"""Tests of judge.py on invented data: python3 test_judge.py (no result of the solver is read)."""
import contextlib
import io
import os
import tempfile
import unittest

import numpy as np

import judge as j


def put(path, columns, tail=""):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    data = np.array(list(columns.values())).T
    with open(path, "w") as f:
        f.write(",".join(columns) + "\n" + "\n".join(",".join(f"{v:.12e}" for v in r) for r in data) + "\n" + tail)


class Judge(unittest.TestCase):
    def setUp(self):
        self.t = tempfile.TemporaryDirectory()
        self.d = self.t.name

    def tearDown(self):
        self.t.cleanup()

    def verdict(self, check, code, missed=()):
        with contextlib.redirect_stdout(io.StringIO()) as s:
            got = j.main([check, self.d])
        text = s.getvalue()
        self.assertEqual(got, code, text)
        for m in missed:
            self.assertIn(f"MISSED   {m}", text)
        return text

    # check 5
    def hole(self, growth=0.0, order=4.0, tail="", t_end=1000):
        t = np.arange(0, t_end + 1.0, 10)
        for name, h in (("low", 2.0), ("medium", 4 / 3), ("high", 1.0)):
            c = 1e-6 * h**order * (1 + growth * t / 1000) * (1 + 5 * np.exp(-t / 10))
            put(f"{self.d}/check5/{name}.csv", {"t": t, "constraint": c, "metric_error": c, "irreducible_mass": 0 * t + j.HORIZON}, tail if name == "high" else "")

    def test_5(self):
        self.hole()
        self.verdict("5", 0)
        self.hole(growth=-0.3)                                    # an error that falls is no fault
        self.verdict("5", 0)
        self.hole(growth=0.3)                                     # the drift known at spin 0.7M
        self.verdict("5", 1, ["5b run low", "5b run medium", "5b run high"])
        self.hole(order=3.0)
        self.verdict("5", 1, ["5c"])
        self.hole(t_end=500, tail="# not finite at t = 510\n")
        self.verdict("5", 1, ["5a run high", "5c"])

    # check 6
    def star(self, lost=5e-4, order=4.0, size=0.003, speed=1.0, turn=0.0, t_end=384.0):
        t = np.arange(0, t_end + 0.1, 4.8)
        put(f"{self.d}/check6/star.csv", {"mass": np.array([0.61]), "number": np.array([0.627])})
        for name, h in (("low", 0.4 / 0.24), ("medium", 1.25), ("high", 1.0)):
            put(f"{self.d}/check6/{name}.csv", {
                "t": t, "number": 0.627 * (1 - lost * h**order * t / 384), "amplitude": 0.05 * (1 - size * np.sin(t / 20) ** 2),
                "x": -16 + 0.08 * speed * t, "y": -12 + 0.06 * speed * t, "z": turn * t, "hamiltonian": 0 * t})

    def test_6(self):
        self.star()
        self.verdict("6", 0)
        self.star(lost=2e-3)
        self.verdict("6", 1, ["6b run high"])
        self.star(size=0.02)
        self.verdict("6", 1, ["6c run high"])
        self.star(speed=0.98)
        self.verdict("6", 1, ["6d run high"])
        self.star(turn=0.002)
        self.verdict("6", 1, ["6d run high"])
        self.star(order=1.0)
        self.verdict("6", 1, ["6e"])
        self.star(lost=1e-7, order=0.0)
        self.verdict("6", 0)
        self.star(t_end=200.0)
        self.verdict("6", 1, ["6a run high", "6e", "6b, 6c, 6d"])

    def test_nothing_there(self):
        for c in j.CHECKS:
            self.d = self.t.name + "/empty"
            self.verdict(c, 2)


if __name__ == "__main__":
    unittest.main()
