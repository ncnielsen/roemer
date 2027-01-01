"""Tests of judge.py on made-up data with known answers: python3 test_judge.py (no output of the solver is read)."""
import contextlib
import io
import os
import sys
import tempfile
import unittest

import h5py
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import judge as j  # noqa: E402


def write(folder, name, growth=1.0, early=1.0, mass=0.0, drift=1.0, end=500.0, lost=False):
    """The constraint is `early` to 100M, 1 to 200M and `growth` afterwards; the mass changes evenly by `mass`; the metric's error ends at `drift`."""
    t, s = np.arange(0, end + 1, 4.0), np.arange(0, end + 1, 20.0)
    with h5py.File(f"{folder}/{name}.h5", "w") as f:
        for series, c in (("constraints", dict(t=t, gh_constraint=1e-4 * np.where(t < 100, early, np.where(t <= 200, 1.0, growth)))),
                          ("horizon", dict(t=s, found=np.where(lost & (s > 300), 0.0, 1.0), irreducible_mass=1 + mass * np.maximum(s - 20, 0) / (end - 20))),
                          ("metric_error", dict(t=t, metric_error=np.where(t > end - 100, drift, 1.0)))):
            for k, v in c.items():
                f[f"{series}/{k}"] = v


class Judge(unittest.TestCase):
    def judged(self, held, new, grids=("41",), strong=(10.0, 1.0)):
        with tempfile.TemporaryDirectory() as d, contextlib.redirect_stdout(io.StringIO()) as out:
            for g in grids:
                write(d, f"held_{g}", end=j.END[g], **held)
                write(d, f"new_{g}", end=j.END[g], **new)
            write(d, "held_41_double", growth=strong[0]), write(d, "new_41_double", growth=strong[1])
            code = j.main([d, "41"])
            return code, out.getvalue()

    def test_all_met(self):
        code, text = self.judged(dict(growth=2.0, mass=0.002), dict(growth=1.05, mass=-0.001, drift=1.05))
        self.assertEqual((code, text.count("met  ")), (0, 5), text)
        self.assertIn("-0.1000 %", text)

    def test_each_miss(self):
        held = dict(growth=2.0, mass=0.004)
        for what, new in (("H1", dict(growth=1.2)), ("H2", dict(early=1.3)), ("H3", dict(mass=0.0045)), ("H3", dict(lost=True)), ("H4", dict(drift=1.2))):
            code, text = self.judged(held, new)
            self.assertEqual((code, text.count("MISSED"), f"MISSED   {what}" in text), (1, 1, True), text)

    def test_a_held_edge_that_does_not_grow_says_nothing(self):
        code, text = self.judged(dict(growth=1.2), dict(growth=1.0))
        self.assertEqual(code, 0)
        self.assertIn("nothing  H1", text)

    def test_strong_damping(self):
        good = dict(growth=2.0), dict(growth=1.0)
        self.assertIn("MISSED   H5", self.judged(*good, strong=(10.0, 1.2))[1])
        code, text = self.judged(*good, strong=(2.0, 1.0))
        self.assertEqual(code, 0)
        self.assertIn("nothing  H5", text)

    def test_something_missing(self):
        with tempfile.TemporaryDirectory() as d, contextlib.redirect_stdout(io.StringIO()):
            write(d, "held_41")
            self.assertEqual(j.main([d]), 2)

    def test_a_run_that_broke_off(self):
        with tempfile.TemporaryDirectory() as d, contextlib.redirect_stdout(io.StringIO()):
            write(d, "held_41"), write(d, "new_41", end=300.0)
            self.assertEqual(j.main([d, "41"]), 2)


if __name__ == "__main__":
    unittest.main()
