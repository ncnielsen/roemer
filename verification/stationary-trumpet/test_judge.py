"""Tests of judge.py on made-up data with known answers: python3 test_judge.py (no output of the solver is read)."""
import contextlib
import io
import math
import os
import sys
import tempfile
import unittest

import h5py
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import exact_slice  # noqa: E402
import judge as j  # noqa: E402

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "new-checks-0.16b", "reference"))
import trumpet  # noqa: E402

GRIDS = {"low": (6.0, 65, 8), "medium": (4.0, 97, 8), "high": (3.0, 129, 8), "coarse": (6.0, 65, 7), "near-default": (1.5, 65, 6), "near-plain": (1.5, 65, 6)}


def write(folder, name, times, metric=lambda r, t: 0 * r, stretch=0.0, lapse=lambda r, t: 0 * r, K=0.0, result=None, spoil=None):
    """A run on its grid (the rows y = -h, 0, h only): the exact slice at r/(1 + stretch), so R = 2 lies at r = (1 + stretch) 1.1296, with `metric`
    added to gt_xx, a lapse with `lapse` added and K with the number K added. `spoil`: a number put on every point next to a face of a box, and on y = -h and h."""
    h0, n, levels = GRIDS[name]
    hole = 3 * [0.5 * h0 / 2 ** (levels - 1)]
    os.makedirs(f"{folder}/{name}_fields", exist_ok=True)
    blocks = []
    for k, t in enumerate(times):
        with h5py.File(f"{folder}/{name}_fields/{k:06d}.h5", "w") as f:
            for level in range(levels):
                h = h0 / 2**level
                x = (np.arange(n) - n // 2) * h
                X, Y = np.meshgrid(x, [-h, 0.0, h])
                d = np.stack([X - hole[0], Y - hole[1], 0 * X - hole[2]])
                r = np.sqrt((d**2).sum(0))
                e = {c: v.reshape(r.shape) for c, v in exact_slice.exact(np.maximum(r / (1 + stretch), 0.3).ravel()).items()}
                R, q = e["areal"], e["q"]
                a, trace = e["alpha"] + lapse(r, t), e["K"] + K
                m = d / r
                # the metric of a sphere's radius and surface, every component
                along, across = q ** (4 / 3), q ** (-2 / 3)
                g = {p: across * (p[0] == p[1]) + (along - across) * m["xyz".index(p[0])] * m["xyz".index(p[1])] for p in ("xx", "xy", "xz", "yy", "yz", "zz")}
                g["xx"] = g["xx"] + metric(r, t)
                # chi such that the areal radius measured across the radius is R also with the changed gt_xx
                measured = 0.5 * (g["xx"] + g["yy"] + g["zz"] - sum((1 if p[0] == p[1] else 2) * v * m["xyz".index(p[0])] * m["xyz".index(p[1])] for p, v in g.items()))
                v = {"alpha": a, "K": trace, "chi": measured * r**2 / R**2, **{"gt_" + p: c for p, c in g.items()}}
                for c, field in v.items():
                    if spoil is not None:
                        field = field.copy()
                        field[[0, 2]] = spoil
                        field[:, :4] = field[:, -4:] = spoil
                    f[f"level{level + 1}_box1/{c}"] = field[None]
                blocks.append([k, level + 1, 1, x[0], -h, 0.0, h, n, 3, 1])
    with h5py.File(f"{folder}/{name}.h5", "w") as f:
        f["fields/t"] = np.array(times, float)
        for i, c in enumerate(("output", "level", "box", "x0", "y0", "z0", "dx", "nx", "ny", "nz")):
            f["fields_blocks/" + c] = np.array(blocks, float)[:, i]
        f.attrs["run_file"] = f"[initial_data]\nposition = {hole}\n"
        f.attrs["result"] = result or f"completed to t = {times[-1]}"


class Judge(unittest.TestCase):
    def setUp(self):
        self.t = tempfile.TemporaryDirectory()
        self.d = self.t.name

    def tearDown(self):
        self.t.cleanup()

    def verdict(self, what, code, *said):
        with contextlib.redirect_stdout(io.StringIO()) as s:
            got = j.main([what, self.d])
        self.assertEqual(got, code, s.getvalue())
        for text in said:
            self.assertIn(text, s.getvalue())
        return s.getvalue()

    def test_the_exact_slice(self):
        self.assertAlmostEqual(j.R_HORIZON, 1.12961098, 7)
        self.assertAlmostEqual(j.LAPSE_HORIZON, 0.376179, 6)
        self.assertAlmostEqual(j.K_HORIZON, 0.066811, 6)
        r = np.array([0.001, 0.1, 0.5, 0.6, 1.0, 3.0, 40.0, 333.0])
        e = exact_slice.exact(r)
        for a, R in zip(e["alpha"], e["areal"]):                   # against check 7's program
            self.assertAlmostEqual(trumpet.radius(a), R, 8)
        # the two equations, by differences between radii: r R' = q a R, and the shift at rest
        x, h = np.linspace(-1, 5, 50), 1e-3
        at = lambda s: exact_slice.exact(np.exp(x + s * h))
        slope = lambda f: (8 * (f(1) - f(-1)) - f(2) + f(-2)) / (12 * h)
        shift = lambda s: np.exp(x + s * h) * exact_slice.normal_shift(at(s)["alpha"], at(s)["areal"]) / (at(s)["areal"] * at(s)["q"])
        e, r = at(0), np.exp(x)
        self.assertLess(np.abs(slope(lambda s: at(s)["areal"]) / (e["q"] * e["alpha"] * e["areal"]) - 1).max(), 1e-9)
        gamma = -(slope(lambda s: at(s)["q"] ** (-4 / 3)) + 2 * (e["q"] ** (-4 / 3) - e["q"] ** (2 / 3))) / r
        self.assertLess(np.abs(0.75 * gamma - shift(0) + shift(0) * slope(shift) / r).max(), 1e-9)

    # an error of the size `size` in run low, that falls with the spacing to the power `order`; its largest value is at r = 2M
    def three(self, size=1e-3, order=4.0, **more):
        for name, h in (("low", 1.0), ("medium", 2 / 3), ("high", 0.5), ("coarse", 2.0)):
            bump = lambda r, t, e=size * h**order: e * np.exp(-((r - 2.0) ** 2)) * (t > 0)
            write(self.d, name, more.get(name, {}).get("times", [0.0, 50.25]), metric=bump, stretch=more.get("stretch", 0.0), spoil=more.get("spoil"), result=more.get(name, {}).get("result"))

    def test_the_criteria(self):
        self.three()
        self.verdict("check", 0, "b: order from low to high: 4.0", "order from coarse to low: 4.0", "0.0999", "R = 2M at r = 1.1296110M")
        self.three(size=1.3e-3)
        self.verdict("check", 1, "MISSED   a: run low", "met      b")
        self.three(order=2.8)
        self.verdict("check", 1, "met      a: run low", "MISSED   b")

    def test_points_that_must_not_be_used(self):
        self.three(spoil=7.0)                                      # beside the axis and next to the faces
        self.verdict("check", 0)

    def test_the_horizon(self):
        self.three(stretch=1e-4)
        self.verdict("check", 0, "R = 2M at r = 1.1297239M (+0.01000 %), lapse there 0.3761795 (")

    def test_a_run_that_breaks_off(self):
        self.three(low={"times": [0.0, 20.0], "result": "failed at t = 21: not finite"})
        self.verdict("check", 1, "MISSED   a: run low breaks off", "MISSED   b: no order")
        self.three(medium={"times": [0.0, 20.0], "result": "failed at t = 21: not finite"})
        self.verdict("check", 1, "MISSED   a: run medium breaks off", "met      b")
        self.three(coarse={"times": [0.0, 20.0], "result": "failed at t = 21: not finite"})
        self.verdict("check", 0)                                   # reported only
        os.remove(self.d + "/high.h5")
        self.verdict("check", 2, "no verdict")

    # the edges: a drift of the lapse at 40M, a moved horizon, a changed metric
    def near(self, name, drift=0.0, stretch=0.0, size=0.0, K=0.0, times=None, result=None):
        # (before 300M every number is far off: it must not enter)
        write(self.d, name, times or [0.0, 295.0, 300.0, 325.0, 350.0, 375.0, 400.125], stretch=stretch, K=K, result=result,
              lapse=lambda r, t: (drift if t >= 300 else 0.1) * np.clip((r - 10) / 20, 0, 1), metric=lambda r, t: (size if t >= 300 else 0.1) * np.exp(-((r - 5.0) ** 2)))

    def test_the_edges(self):
        moved = float(np.subtract(*exact_slice.exact([40.0, 40.0 / (1 + 2e-5)])["alpha"]))        # what the moved slice alone changes at 40M
        self.near("near-default", drift=4e-4, stretch=2e-5, size=1e-3)
        self.near("near-plain", drift=1e-4, stretch=2e-5, size=0.9e-3)
        text = self.verdict("edges", 0, f"lapse at r = 40M: change {4e-4 - moved:.3e} with the default, {1e-4 - moved:.3e} with plain Sommerfeld; counts for plain", "plain Sommerfeld is better for one hole")
        self.assertEqual(text.count("does not count"), 4)
        self.assertIn(f"coordinate radius of R = 2M: change {2e-5 * j.R_HORIZON:.3e}", text)
        self.near("near-plain", drift=3e-4, stretch=2e-5, size=0.2e-3, K=1e-3)      # one for, one against
        self.verdict("edges", 0, "K where R = 2M: change", "counts for default", "counts for plain", "the two edges: mixed")
        self.near("near-plain", drift=4e-4, stretch=1e-3, size=1e-3)
        self.verdict("edges", 0, "the default is better for one hole")
        self.near("near-default", drift=9e-6)                       # below the floor
        self.near("near-plain", drift=1e-6)
        self.verdict("edges", 0, "the two edges: mixed")

    def test_an_edge_that_breaks_off(self):
        self.near("near-default")
        self.near("near-plain", times=[0.0, 100.0], result="failed at t = 101: not finite")
        self.verdict("edges", 0, "breaks off", "the default is better for one hole")
        self.near("near-default", times=[0.0, 100.0], result="failed at t = 101: not finite")
        self.verdict("edges", 0, "the two edges: mixed")

    def test_the_rule(self):
        self.assertEqual(j.counts(2.1e-5, 1e-5), "plain")
        self.assertEqual(j.counts(1e-5, 2e-5), "default")
        self.assertIsNone(j.counts(1.9e-5, 1e-5))
        self.assertIsNone(j.counts(1e-5, 0.0))
        self.assertEqual(j.counts(1.0, math.nan), "default")


if __name__ == "__main__":
    unittest.main()
