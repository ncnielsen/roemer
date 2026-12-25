"""Tests of tracer.py on invented series whose shape is known: python3 test_tracer.py"""
import os
import tempfile
import unittest

import numpy as np

import tracer as tr

FIELDS = ["chi", "K_hat", "alpha"]


def put(path, t, v, kind="state", first=(0.0, 0.0, 0.0), boundary="periodic", fields=FIELDS, term=None, h=0.5):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    head = (f'kind = "{kind}"\nunits = "G = c = 1"\ntime = {float(t)}\npoints = {list(v.shape[:3])}\nspacing = [{h}, {h}, {h}]\nfirst = {list(first)}\nboundary = "{boundary}"\n'
            f"boundary_layers = {0 if boundary == 'periodic' else 3}\nfields = {fields}\n" + (f'term = "{term}"\n' if term else "")).replace("'", '"')
    with open(path, "wb") as f:
        f.write(b"trace-state 1\n%d\n" % len(head) + head.encode() + v.astype("<f8").tobytes())


class Tracer(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.a, self.b = self.tmp.name + "/a", self.tmp.name + "/b"

    def tearDown(self):
        self.tmp.cleanup()

    def run_series(self, extra, shape=(20, 1, 1), times=np.arange(0, 10.01, 0.1), boundary="periodic", h=0.5):
        for f in (self.a, self.b):
            if os.path.isdir(f):
                [os.remove(os.path.join(f, n)) for n in os.listdir(f)]
        x = np.arange(shape[0])[:, None, None, None] + np.zeros((*shape, 3))
        for k, t in enumerate(times):
            v = 1 + 0.1 * np.sin(2 * np.pi * (x / 20 - t)) + np.array([0.0, 0.1, 0.2])
            put(f"{self.a}/{k:04}.state", t, v, boundary=boundary, h=h)
            put(f"{self.b}/{k:04}.state", t, v + extra(t, x, v), boundary=boundary, h=h)
        return tr.trace(tr.states(self.a, self.b))

    def test_nothing_and_rounding(self):
        self.assertTrue(self.run_series(lambda t, x, v: 0)["identical"])
        r = self.run_series(lambda t, x, v: 1e-14 * np.sin(x + t))
        self.assertFalse(r["identical"])
        self.assertEqual((r["levels"], r["place"], r["shape"]), ([], None, None))

    def test_powers_and_exponentials(self):
        wave = lambda t, x: np.cos(2 * np.pi * (x / 20 - t))
        for p in (1, 2, 3):
            r = self.run_series(lambda t, x, v: 1e-7 * t**p * wave(t, x))
            self.assertEqual(r["shape"]["shape"], "power of time", r["shape"])
            self.assertAlmostEqual(r["shape"]["power"], p, delta=0.05)
            self.assertAlmostEqual(r["shape"]["leading_power"], p, delta=0.05)
            self.assertEqual(r["place"], "spread over the grid")
        r = self.run_series(lambda t, x, v: 1e-7 * t * (1 - 0.3 * t + 0.1 * t**2) * wave(t, x))      # bends
        self.assertAlmostEqual(r["shape"]["leading_power"], 1, delta=0.1)
        r = self.run_series(lambda t, x, v: 1e-9 * np.exp(1.3 * t) * wave(t, x))
        self.assertEqual((r["shape"]["shape"], r["shape"]["then"]["shape"]), ("there from the start", "exponential"))
        r = self.run_series(lambda t, x, v: 1e-12 * np.exp(1.3 * t) * wave(t, x))
        self.assertEqual(r["shape"]["shape"], "exponential")
        self.assertAlmostEqual(r["shape"]["rate"], 1.3, delta=0.02)

    def test_not_decided(self):
        rng = np.random.default_rng(1)
        r = self.run_series(lambda t, x, v: 1e-7 * (t > 0) * 10 ** rng.uniform(-1, 0) * np.ones_like(x))
        self.assertEqual(r["shape"]["shape"], "not decided", r["shape"])
        r = self.run_series(lambda t, x, v: 3e-10 * max(t - 9.35, 0))              # too few times
        self.assertEqual(r["shape"]["shape"], "not decided")
        self.assertEqual(self.run_series(lambda t, x, v: 1e-6)["shape"]["shape"], "there from the start")

    def test_jump(self):
        def bump(t, x, v):
            e = np.zeros_like(v)
            e[7, 0, 0, 1] = 1e-5 * (t > 3.05)
            return e
        r = self.run_series(bump)
        j = r["jumps"][0]
        self.assertEqual((r["shape"]["shape"], j["field"], j["point"]["index"], r["place"]), ("jump", "K_hat", [7, 0, 0], "one point"))
        self.assertTrue(j["after"] < 3.05 < j["until"])
        r = self.run_series(lambda t, x, v: bump(t, x, v) + 1e-8 * t)              # on top of a steady growth
        self.assertEqual((r["shape"]["shape"], r["jumps"][0]["field"], len(r["jumps"])), ("power of time", "K_hat", 1))
        r = self.run_series(lambda t, x, v: 1e-6 * max(t - 3.0, 0) * np.ones_like(x))
        self.assertEqual(r["shape"]["shape"], "sudden start of a steady growth", r)

    def test_front(self):
        n = 25
        q = np.indices((n, n, n)).reshape(3, n, n, n)
        layer = (np.minimum(q, n - 1 - q).min(0) - 2)[..., None]
        for speed in (1.0, 1.4142):
            r = self.run_series(lambda t, x, v: 1e-5 * np.clip(t - np.maximum(layer, 0) * 0.5 / speed, 0, None), shape=(n, n, n), times=np.arange(0, 6.01, 0.25), boundary="radiative")
            self.assertEqual((r["place"], r["shape"]["shape"]), ("the outer edge", "inward from the edge"))
            self.assertAlmostEqual(r["shape"]["speed"], speed, delta=0.08 * speed)

    def test_rates(self):
        rng = np.random.default_rng(2)
        terms = {n: rng.normal(size=(20, 1, 1, 3)) for n in ("one", "two", "three")}
        total = sum(terms.values())
        put(f"{self.a}/rates.state", 1, total, "rates")
        for n, v in terms.items():
            put(f"{self.a}/term_{n}.state", 1, v, "rates", term=n)
        put(f"{self.b}/x.state", 1, total + 1e-6 * terms["two"], "rates")
        r = tr.rates(self.a, f"{self.b}/x.state")
        self.assertEqual(r["term"], "two")
        self.assertAlmostEqual(r["factor"], 1e-6, delta=1e-9)
        put(f"{self.b}/x.state", 1, total + 1e-6 * (terms["two"] + terms["three"]), "rates")
        self.assertIsNone(tr.rates(self.a, f"{self.b}/x.state")["term"])
        put(f"{self.b}/x.state", 1, total, "rates")
        self.assertIn("bit for bit", tr.rates(self.a, f"{self.b}/x.state")["verdict"])

    def test_refused(self):
        v = np.ones((20, 1, 1, 3))
        for k in range(3):
            put(f"{self.a}/{k}.state", k, v)
            put(f"{self.b}/{k}.state", k, v, first=(0.25, 0, 0))
        with self.assertRaises(tr.Refused):
            tr.states(self.a, self.b)

    def test_lines(self):
        t = np.arange(0, 20.0, 0.25)
        for name, extra in (("a", 0 * t), ("b", 1e-6 * t**2)):
            np.savetxt(f"{self.tmp.name}/{name}.csv", np.array([t, 2 + np.sin(t) + extra]).T, delimiter=",", header="t,mass", comments="", fmt="%.17g")
        r = tr.trace(tr.lines(f"{self.tmp.name}/a.csv", f"{self.tmp.name}/b.csv"))
        self.assertEqual(r["shape"]["shape"], "power of time")
        self.assertAlmostEqual(r["shape"]["power"], 2, delta=0.02)


if __name__ == "__main__":
    unittest.main()
