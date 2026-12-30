"""Tests on invented data: python3 test_judge.py     (needs numpy)"""
import contextlib, io, os, tempfile, unittest
import numpy as np
import judge as J
import read_run as R


def surface(spin, shift=0.0, nt=64, nf=48, poles=False):
    """the horizon of a hole in quasi-isotropic coordinates, sphere of radius r_+/4, with a field 1 + LAMBDA (2 + cos^2 theta + shift)"""
    rp = 1 + np.sqrt(1 - spin**2); r = rp / 4; th = np.linspace(0, np.pi, nt) if poles else (np.arange(nt) + 0.5) * np.pi / nt; T, F = np.meshgrid(th, np.arange(nf) * 2 * np.pi / nf, indexing="ij")
    S = rp**2 + spin**2 * np.cos(T) ** 2; A = (rp**2 + spin**2) ** 2; n = np.stack([np.sin(T) * np.cos(F), np.sin(T) * np.sin(F), np.cos(T)]); t = np.stack([np.cos(T) * np.cos(F), np.cos(T) * np.sin(F), -np.sin(T)]); f = np.stack([-np.sin(F), np.cos(F), 0 * F])
    o = lambda a: np.einsum("i...,j...->ij...", a, a); g = 5.0 * o(n) + S / r**2 * o(t) + A / S / r**2 * o(f)      # any g_rr: the sphere does not see it
    chi = np.linalg.det(np.moveaxis(g, (0, 1), (-2, -1))) ** (-1 / 3); h = g * chi; u = 2 + np.cos(T) ** 2 + shift
    return np.stack([q.ravel() for q in (T, F, r + 0 * T, chi, R.FAR + R.LAMBDA * u, h[0, 0], h[0, 1], h[0, 2], h[1, 1], h[1, 2], h[2, 2])], 1)


class Reader(unittest.TestCase):
    def test_area_and_average(self):
        for spin, key in ((0.0, "a00"), (0.5, "a05")):
            for poles in (False, True):
                mean, area, chi, spread = R.average(surface(spin, poles=poles)); self.assertLess(abs(area / J.AREA[key] - 1), 1e-3); self.assertLess(abs(mean - 2 - 1 / 3), 2e-3)      # the horizon's area is even in cos(theta)
    def write(self, t, scale=1.0, order=("chi", "h11", "h12", "h13", "h22", "h23", "h33", "phi")):
        """files in the form that GRFolres wrote in the first gate: phi last"""
        os.makedirs(t + "/data/coords"); col = [0, 1, 2] + [3 + R.FIELDS.index(k) for k in order]
        with open(t + "/data/stats_AH1.dat", "w") as f: f.write("# time file area\n"); f.writelines(f"{0.8 * k} {k} {J.AREA['a05'] * scale}\n" for k in range(3)); f.write("2.4 3 nan\n")
        for k in range(3):
            with open(t + f"/data/coords/coords_AH1_{k:06d}.dat", "w") as f: f.write("#  theta  phi  r  " + "  ".join(order) + "\n"); np.savetxt(f, surface(0.5, 0.1 * k)[:, col], fmt="%.14e")
    def test_files_in_either_order(self):
        for order in (("chi", "h11", "h12", "h13", "h22", "h23", "h33", "phi"), tuple(R.FIELDS)):
            with tempfile.TemporaryDirectory() as t:
                self.write(t, order=order); R.main(t, t + "/o.csv"); d = J.table(t + "/o.csv"); self.assertEqual(len(d["t"]), 3)
                self.assertAlmostEqual(d["phi"][2] - d["phi"][0], 0.2, 6); self.assertLess(abs(d["phi"][0] - 7 / 3), 2e-3); self.assertLess(abs(d["area"][0] / J.AREA["a05"] - 1), 1e-3)
    def test_area_against_the_finder(self):
        with tempfile.TemporaryDirectory() as t:
            self.write(t, scale=1.1)
            with self.assertRaises(SystemExit): R.main(t, t + "/o.csv")
            self.assertFalse(os.path.exists(t + "/o.csv"))
    def test_unknown_column(self):
        with tempfile.TemporaryDirectory() as t:
            self.write(t); p = t + "/data/coords/coords_AH1_000000.dat"; 
            with open(p) as f: s = f.read().replace("h33  phi", "h33  Pi")
            with open(p, "w") as f: f.write(s)
            with self.assertRaises(AssertionError): R.points(p)
    def test_finder_misses_are_left_out(self):
        with tempfile.TemporaryDirectory() as t: self.write(t); R.main(t, t + "/o.csv"); self.assertLess(J.table(t + "/o.csv")["t"][-1], 2)


class Word(unittest.TestCase):
    def word(self, **e):
        with tempfile.TemporaryDirectory() as t:
            for n, q in {**dict(a00_coarse=0.0, a05_coarse=0.0, a00_fine=0.0, a05_fine=0.0), **e}.items():
                if q is None: continue
                err, drift, end = (*q, *(0.0, 0.0, 160.0)[len(q):]) if isinstance(q, tuple) else (q, 0.0, 160.0); T = np.arange(0, end + 0.4, 0.8)
                with open(f"{t}/{n}.csv", "w") as f:
                    f.write("t,phi,area,least_chi,spread\n"); f.writelines(f"{x},{J.EXACT[n[:3]] * (1 + err + drift * max(0, x - 100) / 60) * (1 - np.exp(-x / 8))},{J.AREA[n[:3]]},0.15,0.1\n" for x in T)
            o = io.StringIO()
            with contextlib.redirect_stdout(o): code = J.main(["runs", t])
            return code, o.getvalue().strip().splitlines()[-1]
    def test_words(self):
        self.assertEqual(self.word(), (0, "word: ours"))
        self.assertEqual(self.word(a00_coarse=-0.0035, a05_coarse=-0.0158), (0, "word: alike"))
        self.assertEqual(self.word(a00_coarse=0.0035, a05_coarse=0.0158), (0, "word: not decided"))
        self.assertEqual(self.word(a05_coarse=-0.0158), (0, "word: not decided"))
    def test_two_spacings(self): self.assertIn("two spacings", self.word(a05_fine=None)[1])
    def test_not_settled(self): self.assertIn("not settled", self.word(a05_fine=(0.0, 0.004))[1])
    def test_short(self): self.assertEqual(self.word(a05_fine=(0.0, 0.0, 90.0))[0], 2)



class Where(unittest.TestCase):
    def test_place(self):
        """a made-up saved state: two levels, ghost cells filled with nonsense, one spike"""
        try: import h5py
        except ImportError: self.skipTest("h5py is not here")
        import where
        kind = np.dtype([(k, "i4") for k in ("lo_i", "lo_j", "lo_k", "hi_i", "hi_j", "hi_k")]); names = ["chi", "K", "Theta", "phi", "Pi"]
        with tempfile.TemporaryDirectory() as t:
            with h5py.File(t + "/c.hdf5", "w") as f:
                f.attrs["num_components"] = 5
                for i, k in enumerate(names): f.attrs[f"component_{i}"] = np.bytes_(k)
                for l, (dx, boxes) in enumerate(((2.0, [(0, 0, 0, 7, 7, 3), (8, 0, 0, 15, 7, 3), (0, 8, 0, 7, 15, 3), (8, 8, 0, 15, 15, 3)]), (1.0, [(8, 8, 0, 23, 23, 7)]))):
                    g = f.create_group(f"level_{l}"); g.attrs["dx"] = dx; g.attrs["time"] = 20.0; g["boxes"] = np.array(boxes, dtype=kind); parts = []
                    for b in boxes:
                        a = np.full((5, b[5] - b[2] + 3, b[4] - b[1] + 3, b[3] - b[0] + 3), 99.0); a[:, 1:-1, 1:-1, 1:-1] = 0; a[3, 1:-1, 1:-1, 1:-1] = 1
                        if l == 0 and b[:2] == (0, 8): a[2, 1 + 3, 1 + 6, 1 + 0] = -5.0        # cell (0, 14, 3)
                        parts.append(a.ravel())
                    g["data:datatype=0"] = np.concatenate(parts); g["data:offsets=0"] = np.cumsum([0] + [len(q) for q in parts])
            r = {(l, v): (q, x) for l, dx, time, v, q, x in where.scan(t + "/c.hdf5")}
            self.assertEqual(r[0, "Theta"], (5.0, (-15.0, 13.0, 7.0))); self.assertEqual(r[1, "Theta"][0], 0.0); self.assertEqual(r[0, "phi"][0], 0.0)


class Settings(unittest.TestCase):
    def test_damping_as_in_the_example(self):
        """kappa1 times the longest time step is at most the example's 0.5 in every run, and only kappa1 differs from the first run"""
        import make_runs as M
        read = lambda s: dict(q.split(" = ", 1) for q in s.splitlines() if " = " in q)
        for n, a in M.RUNS.items():
            d = read(M.make(*a)); self.assertLessEqual(float(d["kappa1"]) * float(d["L_full"]) / float(d["N_full"]) * float(d["dt_multiplier"]), 0.5 + 1e-12, n)
        here = os.path.dirname(os.path.abspath(__file__))
        with open(os.path.join(here, "../runs/a05_coarse_first.txt")) as f: old = read(f.read())
        new = read(M.make(*M.RUNS["a05_coarse"])); self.assertEqual({k for k in old.keys() | new.keys() if old.get(k) != new.get(k)}, {"kappa1"})


if __name__ == "__main__": unittest.main()
