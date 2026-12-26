#!/usr/bin/env python3
"""Tests of judge.py on invented data and on the known runs' numbers: python3 -m unittest test_judge.py"""
import contextlib, io, json, math, os, tempfile, unittest
from unittest import mock
import judge as J

SO = J.second_order(J.SECOND); N1, N2 = J.JUDGED
def scaled(rp, re):
    """An invented spectrum with these ratios: the shells around the peak scaled by rp, all others by the factor that gives re."""
    base = {k: w for k, w in SO.items() if k <= 3 + 1e-9}
    make = lambda f: {k: w * (rp if 0.98 < k < 1.32 else f) for k, w in base.items()}
    e0, e1 = J.energy(make(0)), J.energy(make(1)); return make((re * J.energy(SO) - e0) / (e1 - e0))

class Known(unittest.TestCase):
    def test_numbers_of_the_known_runs(self):
        """The runs of December against the numbers sigw_compare gave for them (README of scalar-induced-gw) and Fig. 4."""
        self.assertAlmostEqual(J.peak(SO), 2.6125, 4); self.assertAlmostEqual(J.energy(SO), 0.8786, 4)
        for file, a, want in (("comparison_n256.csv", "1e-6", (1.096, 1.132)), ("comparison_n256.csv", "1e-3", (0.946, 1.003)), ("comparison_n256_face.csv", "1e-6", J.KNOWN[1e-6]), ("comparison_n256_face.csv", "1e-3", J.KNOWN[1e-3])):
            s = {float(r["k_over_kstar"]): float(r["roemer"]) for r in J.rows(J.HERE + "/../scalar-induced-gw/reference/" + file) if r["a_zeta"] == a}
            for got, w in zip(J.ratios(s, SO), want): self.assertAlmostEqual(got, w, 3)
    def test_figure(self):
        f = J.figure(); self.assertEqual(12, len(f)); self.assertEqual((0.5431, 0.8372), f[1e-2]); self.assertEqual(f[4e-3][0], J.CRITERIA[2][2])

class Verdict(unittest.TestCase):
    def run_(self, a, b): return J.verdict({N1: a, N2: b}, SO)
    def test_edges(self):
        ok = (scaled(0.54, 0.84), scaled(0.6624, 0.92)); self.assertTrue(self.run_(*ok)[1])
        for a, b, passed in ((scaled(0.4996, 0.84), ok[1], True), (scaled(0.4994, 0.84), ok[1], False), (scaled(0.5804, 0.84), ok[1], True), (scaled(0.5806, 0.84), ok[1], False), (scaled(0.54, 0.7813), ok[1], True), (scaled(0.54, 0.7811), ok[1], False),
                             (scaled(0.54, 0.8987), ok[1], True), (scaled(0.54, 0.8989), ok[1], False), (ok[0], scaled(0.6128, 0.92), True), (ok[0], scaled(0.6126, 0.92), False), (ok[0], scaled(0.7120, 0.92), True), (ok[0], scaled(0.7122, 0.92), False), (ok[0], scaled(0.6624, 0.5), True)):
            r = self.run_(a, b); self.assertEqual(passed, r[1], r[0])
    def test_a_failed_run_is_a_miss(self):
        for s in ((None, scaled(0.6624, 0.9)), (scaled(0.54, 0.84), None)): self.assertFalse(self.run_(*s)[1])

class Reading(unittest.TestCase):
    def attrs(self, name=N1, **k):
        with open(f"{J.HERE}/runs/{name}.toml") as f: return {"result": "completed to t = 6.28", "git_commit": "71238d3d7af9", "run_file": f.read()} | k
    def spectrum(self, attrs, t=2 * math.pi, bad=None):
        k = [float(b) for b in range(1, 129)]; w = [1e-4 * b for b in k]
        if bad is not None: w[bad] = math.nan
        return J.spectrum(attrs, N1, 1e-2, t, k, w)
    def test_good(self): s, _ = self.spectrum(self.attrs()); self.assertEqual(60, len(s)); self.assertAlmostEqual(23.0, s[1.15])
    def test_failures(self):
        for got in (self.spectrum(self.attrs(), bad=59), self.spectrum(self.attrs(), t=6.0), self.spectrum(self.attrs(), t=None), self.spectrum(self.attrs(result="failed at t = 3: x"))): self.assertIsNone(got[0])
        self.assertIsNotNone(self.spectrum(self.attrs(), bad=60)[0])
    def test_refused(self):
        for k in (dict(result=""), dict(git_commit="unknown"), dict(git_commit="86954e9c2e89"), dict(resumed_by="x"), dict(run_file=self.attrs(N2)["run_file"])):
            with self.assertRaises(J.Refused, msg=k): self.spectrum(self.attrs(**k))
        with self.assertRaises(J.Refused): J.read("/nonexistent", N1, 1e-2)

class Reported(unittest.TestCase):
    def test_grid(self):
        g = lambda *a: J.grid(*a)[3]
        self.assertIn("CAN EXPLAIN", g(0.50, 0.46, 0.54)); self.assertIn("CAN EXPLAIN", g(0.50, 0.46, 0.52)); self.assertIn("DOES NOT", g(0.50, 0.49, 0.54)); self.assertIn("DOES NOT", g(0.50, 0.54, 0.54)); self.assertIn("DOES NOT", g(0.50, 0.498, 0.54))
        self.assertEqual("CANNOT TELL", g(0.535, 0.48, 0.54)); self.assertEqual("CANNOT TELL", g(0.540, 0.538, 0.543))
    def test_growth(self):
        self.assertEqual("GROWS STEADILY", J.growth([-3.8, -4.5, -5, -8])); self.assertEqual("GROWS STEADILY", J.growth([-3.8, -3.4, -5, -8])); self.assertEqual("DOES NOT GROW STEADILY", J.growth([-3.8, -8, -5, -8])); self.assertEqual("CANNOT TELL", J.growth([-3.8, -4, -4, -5]))
    def test_the_whole_way(self):
        spectra = {N1: scaled(0.50, 0.77), N2: scaled(0.63, 0.86), "sigw_n256_a2e-3": scaled(0.75, 0.90), "sigw_n192_a1e-2": scaled(0.45, 0.70)}
        def go(f, d):
            o = io.StringIO()
            with contextlib.redirect_stdout(o): f(d)
            return o.getvalue()
        second = lambda p, keep=J.second_order: keep(J.SECOND)
        with tempfile.TemporaryDirectory() as d, mock.patch.object(J, "read", lambda f, n, a: (spectra[n], "completed", {"git_commit": J.PROGRAM})), mock.patch.object(J, "second_order", second):
            with self.assertRaises(J.Refused): J.report(d)
            out = go(J.judge, d); self.assertIn("VERDICT: MISSED", out); self.assertIn("MISSED sigw_n256_a1e-2 R_E", out)
            with open(d + "/judgement.json") as f: before = f.read()
            with self.assertRaises(J.Refused): J.judge(d)
            out = go(J.report, d); self.assertIn("stays MISSED", out); self.assertEqual(2, out.count("CAN EXPLAIN")); self.assertIn("GROWS STEADILY", out)
            with open(d + "/judgement.json") as f: self.assertEqual(before, f.read())
            spectra["sigw_n192_a1e-2"] = None; self.assertEqual(2, go(J.report, d).count("CANNOT TELL"))

if __name__ == "__main__": unittest.main()
