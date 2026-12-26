"""Tests of judge.py on invented data: python3 test_judge.py (no result of the solver is read)."""
import contextlib
import csv
import io
import os
import tempfile
import unittest

import numpy as np

import judge as j


def put(path, head, rows, tail=""):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as f:
        f.write(head + "\n" + "\n".join(",".join(f"{v:.12e}" if not isinstance(v, str) else v for v in r) for r in rows) + "\n" + tail)


def verdict(check, folder):
    with contextlib.redirect_stdout(io.StringIO()) as s:
        code = j.main([check, folder])
    return code, s.getvalue()


class Judge(unittest.TestCase):
    def setUp(self):
        self.t = tempfile.TemporaryDirectory()
        self.d = self.t.name

    def tearDown(self):
        self.t.cleanup()

    # check 1
    def waves(self, w, g, overtone=3.0, t_end=100.0, bad=None):
        t = np.arange(0, t_end + 0.1, 0.25)
        rng = np.random.default_rng(3)
        cols = [t]
        for r in (10, 15, 20, 25, 30):
            u = t - r - 8.0
            ww = bad if bad and r == 25 else w
            after = np.exp(-g * u) * np.cos(ww * u) + overtone * np.exp(-0.2739 * u) * np.cos(0.3467 * u + 1.0)
            y = np.where(u < 0, (1 + overtone) * np.exp(-(np.minimum(u, 0) / 3) ** 2), after) + 1e-3 * rng.normal(size=len(t))
            cols.append(0.02 / r * y)
        put(f"{self.d}/check1/waves.csv", "t," + ",".join(f"r{r}_l2m0_re" for r in (10, 15, 20, 25, 30)), np.array(cols).T)

    def test_1(self):
        self.waves(0.3737, 0.0890)
        self.assertEqual(verdict("1", self.d)[0], 0)
        self.waves(0.3737 * 1.04, 0.0890)
        self.assertEqual(verdict("1", self.d)[0], 1)
        self.waves(0.3737, 0.0890 * 1.15)
        self.assertEqual(verdict("1", self.d)[0], 1)
        self.waves(0.3737, 0.0890, bad=0.40)                    # one judged radius is enough to fail
        self.assertEqual(verdict("1", self.d)[0], 1)
        self.waves(0.3737, 0.0890, t_end=70.0)                  # too short: no verdict
        self.assertEqual(verdict("1", self.d)[0], 2)

    # check 2
    def laws(self, change=1.0, leave_out=None):
        rows = [[n, m * (1 + mp / 100) * change, 2e-3, 1.4, r * (1 + rp / 100)] for n, (m, mp, r, rp) in j.READ.items() if n != leave_out]
        put(f"{self.d}/check2/laws.csv", "law,m_max,rho_c_max,m_14,r_14_km", rows)

    def test_2(self):
        for change, code in ((1.0, 0), (1.0019, 0), (1.0021, 1), (0.9979, 1)):
            self.laws(change)
            self.assertEqual(verdict("2", self.d)[0], code)
        self.laws(leave_out="h4")
        self.assertEqual(verdict("2", self.d)[0], 2)

    # check 8
    def gauge(self, order=4.0, size=0.02, t_end=1000, tail="", growth=0.0):
        for a in j.AMPLITUDES:
            for rho in j.RHOS:
                t = np.arange(0, t_end + 1, 10.0)
                e = float(a) * size * t / 1000 * np.exp(growth * t) / rho**order
                put(f"{self.d}/check8/a{a}_rho{rho}.csv", "t,linf_gxx,l2_gxx,mean_gyy", np.array([t, e, e, 0 * t]).T, tail)

    def test_8(self):
        self.gauge()
        self.assertEqual(verdict("8", self.d)[0], 0)
        self.gauge(order=2.0)
        self.assertEqual(verdict("8", self.d)[0], 1)
        self.gauge(size=30.0)                                   # larger than the paper's
        code, text = verdict("8", self.d)
        self.assertEqual(code, 1)
        self.assertIn("MISSED   8b", text)
        self.gauge(t_end=500, tail="# not finite at t = 510\n")
        self.assertEqual(verdict("8", self.d)[0], 1)
        self.gauge(size=0.8)                                    # out of step at rho = 1 only, order 4 beyond: 8c is judged on the finer pair
        self.assertIn("reported 8c", verdict("8", self.d)[1])

    def test_8_reads_the_paper(self):
        with open(f"{j.HERE}/reference/babiuc_fig7.csv") as f:
            rows = list(csv.DictReader(f))
        self.assertEqual(len(rows), 606)
        self.assertTrue(all(float(r["linf_gxx"]) <= 2.01 * float(r["amplitude"]) for r in rows))     # a wave out of step errs by 2A at most

    # check 9
    def scalar(self, off=0.0, curve=0.0, t_end=100.8):
        for name, spin in (("a05_h010", 0.5), ("a05_h0067", 0.5), ("a00_h010", 0.0)):
            t = np.arange(0, t_end + 0.1, 1.6)
            s = np.interp(t, [0, 20, 40, 60, 80, 100, 120], [-100, 3.67, 1.3743, -0.0224, 0.0966, 0.0536, 0.0352]) / 100
            # straight lines have corners at 40, 60 and 80M, which a cubic rounds off: smooth pieces there instead
            for m, v in j.SETTLING.items():
                near = np.abs(t - m) < 6
                s[near] = v / 100
            y = j.LAMBDA * j.EXACT[spin] * (1 + s + off + curve * (t < 90))
            put(f"{self.d}/check9/{name}.csv", "t,found,phi", np.array([t, 0 * t + 1, y]).T)

    def test_9(self):
        self.scalar()
        self.assertEqual(verdict("9", self.d)[0], 0)
        self.scalar(off=-0.008)
        self.assertEqual(verdict("9", self.d)[0], 1)
        self.scalar(curve=0.005)
        code, text = verdict("9", self.d)
        self.assertEqual(code, 1)
        self.assertNotIn("MISSED   9a", text)
        self.scalar(t_end=80)
        self.assertEqual(verdict("9", self.d)[0], 2)

    def test_nothing_there(self):
        for c in j.CHECKS:
            self.assertEqual(verdict(c, self.d + "/empty")[0], 2)


if __name__ == "__main__":
    unittest.main()
