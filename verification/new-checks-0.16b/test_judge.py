"""Tests of judge.py on invented data: python3 test_judge.py (no result of the solver is read)."""
import contextlib
import io
import os
import sys
import tempfile
import unittest

import numpy as np

import judge as j

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "reference"))
import trumpet  # noqa: E402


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

    # check 3
    def wave(self, order=4.0, size=0.2, t_end=100, tail="", xy=1.0):
        for kind in ("diagonal", "axis"):
            for a in ("0.01", "0.1"):
                for rho in (1, 2, 3):
                    t = np.arange(0, t_end + 1.0)
                    e = float(a) * size * t / 100 / rho**order
                    put(f"{self.d}/check3/{kind}_a{a}_rho{rho}.csv", {"t": t, "rms_xx": e, "max_xx": e, "rms_xy": xy * e, "rms_yy": e, "hamiltonian": e}, tail)

    def test_3(self):
        self.wave()
        self.verdict("3", 0)
        self.wave(order=2)
        self.verdict("3", 1, ["3b"])
        self.wave(size=5)
        self.verdict("3", 1, ["3c"])
        self.wave(xy=10)                                          # one component is enough
        self.verdict("3", 1, ["3c A = 0.01, g_xy"])
        self.wave(t_end=60, tail="# not finite at t = 61\n")
        self.verdict("3", 1, ["3a"])

    # check 4
    def flow(self, part=0.5, order=2.0, tail="", t_end=100):
        t = np.arange(0, t_end + 1.0, 5)
        for run, paper in j.FLOW.items():
            e = {"C": part * j.FLOW["C"], "D": part * j.FLOW["C"] / 1.5**order}.get(run, part * paper)
            put(f"{self.d}/check4/{run}.csv", {"t": t, "max_error": e * np.minimum(t / 20, 1), "at_r": 0 * t + 2.1, "mean_error": e * t, "max_field_error": 0 * t, "resets": 0 * t}, tail if run == "D" else "")

    def test_4(self):
        self.flow()
        self.verdict("4", 0)
        self.flow(part=1.1)
        self.verdict("4", 1, ["4b run C", "4b run F"])
        self.flow(order=1.0)
        self.verdict("4", 1, ["4c"])
        self.flow(tail="# stopped at t = 3: recovery\n")
        self.verdict("4", 1, ["4a run D", "4c"])

    # check 7: the exact slice on the paper's grids, in coordinates r = R - R0 (any will do), with an error that falls with the spacing
    def slice(self, lapse=0.0, order=4.0, t_end=100.0, stretch=0.0):
        a = np.linspace(0.0, 0.8, 1601)
        R = np.array([trumpet.radius(v) for v in a])
        k = np.sqrt(np.maximum(a**2 - 1 + 2 / R, 0)) * np.gradient(a, R) / 2
        for name, points, h in (("low", 65, 6 / 128), ("medium", 97, 4 / 128), ("high", 129, 3 / 128)):
            c = (np.arange(points) - points // 2) * h - h / 2
            x, y = [v.ravel() for v in np.meshgrid(c, c)]
            z = 0 * x - h / 2
            r = np.sqrt(x * x + y * y + z * z)
            areal = 1.3125 + 0.9 * r
            off = 1 + lapse * (h / (3 / 128)) ** order
            s = 1 + stretch                                       # a conformal metric that is not flat: radial s, across 1/sqrt(s)
            n = [x / r, y / r, z / r]
            b = 1 / np.sqrt(s)
            g = {p: b * (p[0] == p[1]) + (s - b) * n["xyz".index(p[0])] * n["xyz".index(p[1])] for p in ("xx", "xy", "xz", "yy", "yz", "zz")}
            rows = [{"t": 0 * x + t, "x": x, "y": y, "z": z, "alpha": np.interp(areal, R, a) * off, "chi": b * r**2 / areal**2, "K": np.interp(areal, R, k) * off,
                     **{"gt_" + p: v + 0 * x for p, v in g.items()}} for t in (0.0, 60.0, t_end)]
            put(f"{self.d}/check7/{name}.csv", {c: np.concatenate([q[c] for q in rows]) for c in rows[0]})

    def test_7(self):
        self.slice()
        self.verdict("7", 0)
        self.slice(stretch=0.1)
        self.verdict("7", 0)
        self.slice(lapse=0.001)
        self.verdict("7", 0)
        self.slice(lapse=0.004)
        self.verdict("7", 1, ["7a lapse"])
        self.slice(lapse=0.0015, order=0.0)
        self.verdict("7", 1, ["7b lapse"])
        self.slice(t_end=80.0)
        self.verdict("7", 2)

    # check 10
    def news(self, fall=100.0, start=1e-3, strain=1e-7, u_end=2.5):
        u = np.arange(0, u_end + 0.005, 0.01)
        for a in ("0.01", "0.1"):
            for i, l_max in enumerate((8, 10, 12, 14, 16)):
                n = float(a) * np.exp(-2 * u)
                e = float(a) * start * max(float(a) ** 2 * fall ** (-i), 1e-12)
                put(f"{self.d}/check10/a{a}_l{l_max}.csv", {"u": u, "news": n, "news_error": 0 * u + e, "strain": 1e-9 + n[0] - n, "strain_error": 0 * u + strain * float(a)})

    def test_10(self):
        self.news()
        self.verdict("10", 0)
        self.news(fall=1.5, start=1.0)
        self.verdict("10", 1, ["10a", "10c"])
        self.news(strain=1e-3)
        self.verdict("10", 1, ["10b"])
        self.news(u_end=1.0)
        self.verdict("10", 2)

    def test_nothing_there(self):
        for c in j.CHECKS:
            self.d = self.t.name + "/empty"
            self.verdict(c, 2)


if __name__ == "__main__":
    unittest.main()
