"""Tests on invented data: python3 test_judge.py     (needs numpy; the test of the reader and of the start data also scipy)"""
import os, tempfile, unittest
import numpy as np
import judge as J


def invent(path, speed=1.0, drift=0.0, end=384.0, still=False, note=None, late=0.0):
    t = np.arange(0, end + 1e-9, 4.8 if not still else 1.6); a = np.zeros((len(t), 6)); a[:, 0] = t; a[:, 1] = J.NUMBER * (1 - drift * t / 384); a[:, 2] = 0.0499
    if not still: a[:, 3:] = J.START + np.outer(speed * t - late * t * t / 768, J.V)
    with open(path, "w") as f:
        f.write(",".join(J.COLUMNS) + "\n"); f.writelines(",".join(f"{q:.10f}" for q in r) + "\n" for r in a)
        if note: f.write(note + "\n")


class Runs(unittest.TestCase):
    def setUp(self):
        self.t = tempfile.TemporaryDirectory(); self.a, self.b = (os.path.join(self.t.name, n) for n in "ab"); os.mkdir(self.a); os.mkdir(self.b)
        for n in J.SPACING: invent(f"{self.b}/{n}.csv", 0.939)
    def tearDown(self): self.t.cleanup()
    def word(self, **runs):
        for n, k in runs.items(): invent(f"{self.a}/{n}.csv", **k)
        load = lambda f: {n: J.values(*J.table(f"{f}/{n}.csv")) for n in J.SPACING if os.path.exists(f"{f}/{n}.csv")}
        self.r = {k: ok for k, _, ok, _ in J.row(load(self.a), "invented")}; return J.word(load(self.a), load(self.b))
    def test_right_speed_is_ours(self):
        self.assertEqual(self.word(low=dict(drift=3e-4), medium=dict(drift=1e-4), high=dict(drift=4e-5)), "ours"); self.assertTrue(all(v is True for v in self.r.values()))
    def test_same_miss_is_alike(self):
        self.assertEqual(self.word(low=dict(speed=0.94), medium=dict(speed=0.935), high=dict(speed=0.94)), "alike"); self.assertIs(self.r["6d"], False)
    def test_two_spacings_are_enough_for_the_word_not_for_the_row(self):
        self.assertEqual(self.word(low={}, medium={}), "ours"); self.assertIsNone(self.r["6d"]); self.assertIsNone(self.r["6a"])
    def test_one_spacing_is_not_enough(self): self.assertTrue(self.word(low={}).startswith("not decided"))
    def test_between_is_not_decided(self): self.assertEqual(self.word(low=dict(speed=0.98), medium=dict(speed=0.98)), "not decided")
    def test_too_fast_is_not_alike(self): self.assertEqual(self.word(low=dict(speed=1.06), medium=dict(speed=1.06)), "not decided")
    def test_breakdown(self):
        self.assertTrue(self.word(low={}, medium=dict(end=192, note="# not finite")).startswith("not decided")); self.assertIs(self.r["6a"], False)
    def test_second_half_only(self):
        self.word(low=dict(late=0.1), medium={}); self.assertAlmostEqual(J.values(*J.table(f"{self.a}/low.csv"))["deficit"], 0.075, 6)
    def test_gate(self):
        invent(f"{self.a}/trial.csv", end=4.8); invent(f"{self.a}/rest.csv", still=True, end=48); d, _ = J.table(f"{self.a}/rest.csv"); self.assertTrue(J.gate(self.a))
        invent(f"{self.a}/rest.csv", still=True, end=48, drift=0.1); self.assertFalse(J.gate(self.a))


class Reader(unittest.TestCase):
    """the start star on the plan's coarsest grid, through read_run.py's integral and centroid"""
    def test_star(self):
        from read_run import measure
        from star import Star, moving
        from make_runs import BOXES, OUTER
        s = Star(0.05); store = {}
        for l in range(5):
            h = 6.4 / 2**l; b = BOXES.get(l, (OUTER,) * 3); o = np.array([-b[0] - 3 * h, -b[1] - 3 * h, -3 * h]); n = [int(round(2 * b[0] / h)) + 7, int(round(2 * b[1] / h)) + 7, int(round(b[2] / h)) + 7]
            z, y, x = np.meshgrid(*[o[a] + h * np.arange(n[a]) for a in (2, 1, 0)], indexing="ij"); g, K, al, be, phi, Pi = moving(s, np.stack([x, y, z]), J.V, J.START)
            store[l] = (o, h), {**{"g" + "xyz"[a] + "xyz"[c]: g[a, c] for a in range(3) for c in range(a, 3)}, "phi1": phi.real / 2**0.5, "phi2": phi.imag / 2**0.5, "Kphi1": -Pi.real / 8**0.5, "Kphi2": -Pi.imag / 8**0.5}
        N, A, X, Y, Z = measure(lambda l, v: store[l][1][v], lambda l: store[l][0]); print(f"on the coarsest grid: number {N:.7f}, largest field {A:.7f}, centroid {X:.5f} {Y:.5f}")
        self.assertLess(abs(N / J.NUMBER - 1), 1e-4); self.assertLess(abs(A / 0.05 - 1), 3e-3); self.assertLess(np.hypot(X + 16, Y + 12), 0.02)


if __name__ == "__main__": unittest.main()
