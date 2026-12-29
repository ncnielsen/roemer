"""Tests of judge.py on made-up data with known answers: python3 test_judge.py (no output of the solver is read)."""
import contextlib
import io
import os
import stat
import sys
import tempfile
import unittest

import h5py
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import judge as j  # noqa: E402
import importlib.util  # noqa: E402

spec = importlib.util.spec_from_file_location("made_up_hole", os.path.join(HERE, "..", "stationary-trumpet", "test_judge.py"))
hole = importlib.util.module_from_spec(spec)
sys.modules.pop("judge")                 # (theirs has the same name)
sys.path.insert(0, os.path.join(HERE, "..", "stationary-trumpet"))
spec.loader.exec_module(hole)
hole.GRIDS.update({n: hole.GRIDS["near-default"] for n in ("rate", "sommerfeld", "cubed")})


def judged(*a):
    with contextlib.redirect_stdout(io.StringIO()) as out:
        code = j.main(list(a))
    return code, out.getvalue()


def series(path, name, columns, result="completed to the end"):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with h5py.File(path, "a") as f:
        f.attrs["result"] = result
        for c, v in columns.items():
            f[f"{name}/{c}"] = v


def star(folder, where, name, fine, density):
    """A star's run: 1 at t = 0 and then `density` times the first central density; chi and the lapse sink everywhere by 1e-4 per unit of time."""
    path, dt = f"{folder}/star-{where}/{name}_{fine}", 2 * float(fine)
    t = np.arange(0, (51 if where == "near" else 72) + 1e-9, dt)
    series(path + ".h5", "fluid", dict(t=t, rho_c=1.28e-3 * np.where(t == 0, 1.0, density(t)), rest_mass=1 + 0 * t))
    series(path + ".h5", "constraints", dict(t=t, H_rms=0 * t))
    os.makedirs(path + "_fields")
    x = np.arange(-24, 25) * 1.0
    blocks = []
    for k in range(len(t)):
        with h5py.File(f"{path}_fields/{k:06d}.h5", "w") as f:
            for c in ("chi", "alpha"):
                f[f"level1_box1/{c}"] = np.full((1, 3, 49), 1 - 1e-4 * t[k])
        blocks.append([k, 1, 1, x[0], -1.0, 1.0, 49, 3])
    series(path + ".h5", "fields", dict(t=t))
    series(path + ".h5", "fields_blocks", {c: np.array(blocks)[:, i] for i, c in enumerate(("output", "level", "box", "x0", "y0", "dx", "nx", "ny"))})


class Judge(unittest.TestCase):
    def setUp(self):
        self.t = tempfile.TemporaryDirectory()
        self.d = self.t.name

    def tearDown(self):
        self.t.cleanup()

    def stars(self, cubed):
        # far -0.5 %, rate -2 % (so 0.5 is allowed), plain +0.5 %, with a rise of 1.2 % between 24 and 36 and between 48 and 66 (so 0.4 is allowed)
        rise = lambda t: 0.012 * (((t > 25) & (t < 35)) | ((t > 50) & (t < 60)))
        for fine in j.SPACINGS:
            for where in ("near", "far"):
                star(self.d, where, "rate", fine, lambda t: 1 - 0.02 + 0 * t)
                star(self.d, where, "cubed", fine, cubed)
            star(self.d, "near", "sommerfeld", fine, lambda t: 1.005 + rise(t))
            star(self.d, "far", "sommerfeld", fine, lambda t: 0.995 + rise(t) * (t > 48))
        return judged("star", self.d)

    def test_a_good_star(self):
        code, text = self.stars(lambda t: 0.993 + 0 * t)
        self.assertEqual((code, text.count("MISSED")), (0, 0), text)
        self.assertIn("0.200 from the far edge, allowed 0.500", text)
        self.assertIn("allowed 0.400", text)
        self.assertIn("chi -51.0e-4", text)          # (outputs at 0, 1.5, ...: the first after 50 is 51 on the coarser grid)

    def test_a_star_that_changes_too_much(self):
        self.assertIn("MISSED   S2", self.stars(lambda t: 0.9 + 0 * t)[1])

    def test_a_star_that_rises_and_falls(self):
        code, text = self.stars(lambda t: 0.995 + 0.006 * ((t > 30) & (t < 31.6)) - 0.006 * ((t > 55) & (t < 57)))
        self.assertEqual(code, 1)
        self.assertEqual([text.count(f"MISSED   {s}") for s in ("S2", "S3", "S4")], [0, 2, 2], text)

    def test_something_missing(self):
        self.assertEqual(judged("star", self.d)[0], 2)

    def holes(self, lapse):
        times, near = [300.0, 325.0, 350.0, 375.0, 400.0], f"{self.d}/hole-near"
        for name, a in (("rate", 1e-2), ("sommerfeld", 1e-3), ("cubed", lapse)):
            hole.write(near, name, times, lapse=lambda r, t, a=a: a + 0 * r)
        for grid, e in (("low", 1e-4), ("medium", 1e-4 / 1.5**4), ("high", 1e-4 / 16)):
            hole.write(f"{self.d}/hole-far-cubed", grid, [0.0, 50.0], metric=lambda r, t, e=e: e * np.exp(-((r - 5) ** 2)))
        return judged("hole", self.d)

    def test_a_hole(self):
        code, text = self.holes(1.9e-3)
        self.assertEqual((code, text.count("MISSED")), (0, 0), text)
        code, text = judged("hole", self.d)
        self.assertEqual(text.count("met      H2 cubed"), 2, text)

    def test_a_hole_that_is_worse(self):
        code, text = self.holes(2.1e-3)
        self.assertEqual(code, 1)
        self.assertIn("MISSED   H1 lapse at r = 40M cubed", text)

    def pairs(self, late, louder):
        """`late`: the wave of "cubed" shifted by this time; `louder`: its news by this factor. A program that only writes the news is made for it."""
        t = np.arange(0, 300.1, 0.9375)
        wave = lambda t: np.exp(-(((t - 220) / 40) ** 2)) * np.exp(0.4j * t)
        for name, s in (("rate", 0), ("sommerfeld", 0), ("cubed", late)):
            c = {"t": t}
            for r in (50, 60, 70):
                c |= {f"r{r}_l2m2_re": wave(t - s).real, f"r{r}_l2m2_im": wave(t - s).imag}
            series(f"{self.d}/pair/{name}.h5", "waves", c)
        program = f"{self.d}/program"
        with open(program, "w") as f:
            f.write(f"""#!{sys.executable}
import sys, h5py, numpy as np
u = np.linspace(-10, 200, 2101)
with h5py.File(sys.argv[4], "w") as f:
    f["news/u"] = u
    for l in range(2, 9):
        for m in range(-l, l + 1):
            f[f"news/l{{l}}m{{m}}_re"] = (l == 2 and m == 2) * ({louder} if "cubed" in sys.argv[2] else 1.0) * np.ones(len(u))
            f[f"news/l{{l}}m{{m}}_im"] = 0 * u
""")
        os.chmod(program, os.stat(program).st_mode | stat.S_IXUSR)
        return judged("pair", self.d, program)

    def test_a_pair(self):
        code, text = self.pairs(0.0, 1.004)
        self.assertEqual((code, text.count("MISSED")), (0, 0), text)
        self.assertIn(f"rate: {200 / (16 * np.pi):.5f}", text)       # (a news of 1 for 200)
        self.assertIn("+0.80 %", text)

    def test_a_pair_that_is_late_or_loud(self):
        self.assertIn("MISSED   P2 cubed", self.pairs(1.0, 1.0)[1])
        self.tearDown(), self.setUp()
        self.assertIn("MISSED   P2 cubed", self.pairs(0.0, 1.01)[1])

    def test_a_pair_that_breaks_off(self):
        self.pairs(0.0, 1.0)
        with h5py.File(f"{self.d}/pair/cubed.h5", "a") as f:
            f.attrs["result"] = "stopped"
        code, text = judged("pair", self.d, f"{self.d}/program")
        self.assertEqual(code, 1)
        self.assertIn("MISSED   P1 cubed", text)


if __name__ == "__main__":
    unittest.main()
