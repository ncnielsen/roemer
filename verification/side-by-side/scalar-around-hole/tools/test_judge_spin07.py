"""Tests on invented data: python3 test_judge_spin07.py     (needs numpy and Python 3.11)"""
import contextlib, io, os, tempfile, tomllib, unittest
import numpy as np
import judge_spin07 as J
import make_runs_spin07 as M

RUNS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "../runs")


def other(path, error=0.0, drift=0.0, end=160.0, area=0.0, chi=0.15, step=0.8):
    t = np.arange(0, end + step / 2, step); phi = J.EXACT * (1 + error + drift * np.clip(t - 100, 0, None) / 60) * (1 - np.exp(-t / 8))
    with open(path, "w") as f: f.write("t,phi,area,least_chi,spread\n"); f.writelines(f"{x},{p},{J.AREA * (1 + area)},{chi if x >= 20 else 0.05},0.3\n" for x, p in zip(t, phi))


def ours(path, error=0.0, found=1.0, area=0.0, end=160.0):
    t = np.arange(0, end + 0.1, 1.6)
    with open(path, "w") as f: f.write("t,found,phi,area\n"); f.writelines(f"{x},{found if x > 50 else 1},{J.LAMBDA * J.EXACT * (1 + error) * (1 - np.exp(-x / 8))},{J.AREA * (1 + area)}\n" for x in t)


class Judge(unittest.TestCase):
    def setUp(self): self.dir = tempfile.TemporaryDirectory(); self.t = self.dir.name
    def tearDown(self): self.dir.cleanup()
    def fill(self, coarse=None, fine=None, finest=None, h010=None, h0067=None):
        for n in os.listdir(self.t): os.remove(f"{self.t}/{n}")
        for n, q in (("a07_coarse", coarse), ("a07_fine", fine), ("a07_finest", finest)):
            if q is not None: other(f"{self.t}/{n}.csv", **q)
        for n, q in (("h010", h010), ("h0067", h0067)):
            if q is not None: ours(f"{self.t}/roemer_a07_{n}.csv", **q)
    def say(self, what):
        o = io.StringIO()
        with contextlib.redirect_stdout(o): code = J.main([what, self.t])
        return code, o.getvalue()
    def word(self, **q): self.fill(**q); code, text = self.say("word"); return code, text.strip().splitlines()[-1]

    def test_words(self):
        e = lambda x: dict(error=x); good = dict(coarse=e(0.001), fine=e(0.001))
        self.assertEqual(self.word(**good, h010=e(-0.009), h0067=e(-0.008)), (0, "word: only Roemer differs"))
        self.assertEqual(self.word(**good, h010=e(-0.009), h0067=e(0.002)), (0, "word: only Roemer differs"))
        self.assertEqual(self.word(**good, h010=e(0.002), h0067=e(-0.002)), (0, "word: neither differs"))
        bad = dict(h010=e(-0.009), h0067=e(-0.008))
        self.assertEqual(self.word(coarse=e(-0.009), fine=e(-0.006), **bad), (0, "word: both differ alike"))
        self.assertEqual(self.word(coarse=e(0.009), fine=e(0.006), **bad), (0, "word: not decided"))             # other sign
        self.assertEqual(self.word(coarse=e(-0.05), fine=e(-0.03), **bad), (0, "word: not decided"))             # other size
        self.assertEqual(self.word(coarse=e(-0.009), fine=e(0.001), **bad), (0, "word: not decided"))            # goes away on the finer grid
        self.assertEqual(self.word(coarse=e(-0.009), fine=e(-0.006), h010=e(0.0), h0067=e(0.0)), (0, "word: not decided"))   # only the other code misses

    def test_the_limits(self):
        for x, met in ((0.00299, True), (0.00301, False)): self.assertEqual(J.decide([0, 0], [0, x]) == "neither differs", met)
        for d, settled in ((0.00149, True), (0.00151, False), (-0.00149, True), (-0.00151, False)):
            self.fill(coarse=dict(drift=d)); self.assertEqual(J.conditions(self.t, "a07_coarse")["settled"], settled)

    def test_order_of_runs(self):
        loose = dict(drift=-0.0024); ok = {}
        self.fill(); self.assertIn("run a07_coarse", self.say("next")[1])
        for c in (ok, loose): self.fill(coarse=c); self.assertIn("run a07_fine:", self.say("next")[1])
        self.fill(coarse=ok, fine=ok); self.assertEqual(self.say("next"), (0, "judge\n"))
        self.fill(coarse=loose, fine=ok); self.assertIn("run a07_finest", self.say("next")[1])
        self.fill(coarse=loose, fine=ok, finest=ok); self.assertEqual(self.say("next"), (0, "judge\n"))
        for c in (ok, loose): self.fill(coarse=c, fine=loose); self.assertEqual(self.say("next")[0], 1)
        for c in (dict(chi=0.09), dict(area=-0.011)): self.fill(coarse=c); self.assertEqual(self.say("next")[0], 1)

    def test_next_is_blind(self):
        """however far the average is from the exact value, the order of the runs is the same, and the value is not told"""
        for d in (0.0, -0.0024):
            said = set()
            for e in (0.0, -0.02, 0.05): self.fill(coarse=dict(error=e, drift=d), fine=dict(error=e)); said.add(self.say("next"))
            self.assertEqual(len(said), 1)

    def test_the_pair(self):
        e = dict(h010=dict(error=-0.009), h0067=dict(error=-0.008)); loose = dict(error=0.01, drift=-0.0024)
        self.assertEqual(self.word(coarse=loose, fine={}, **e)[0], 2)                                   # the finest is still to be run
        self.assertEqual(self.word(coarse=loose, fine={}, finest={}, **e), (0, "word: only Roemer differs"))  # the unsettled run is not in the pair
        self.assertIn("not decided: the run at 0.025", self.word(coarse=loose, fine={}, finest=dict(drift=0.003), **e)[1])
        self.assertIn("not decided: stop", self.word(coarse={}, fine=dict(drift=0.003), **e)[1])
        self.assertIn("DOES NOT COUNT", self.say("word")[1])

    def test_roemer_must_count(self):
        for bad in (dict(found=0.0), dict(area=0.02)): self.assertIn("a run of Roemer does not count", self.word(coarse={}, fine={}, h010={}, h0067=bad)[1])
        self.assertEqual(self.word(coarse={}, fine={}, h010={}, h0067=dict(end=90.0))[0], 2); self.assertEqual(self.word(coarse={}, fine={}, h010={})[0], 2)

    def test_bad_tables(self):
        self.fill(coarse=dict(end=120.0)); self.assertEqual(self.say("next")[0], 2)
        self.fill(coarse={}); p = f"{self.t}/a07_coarse.csv"
        with open(p) as f: s = f.read().splitlines()
        with open(p, "w") as f: f.write("\n".join(s + s[-3:]) + "\n")
        self.assertIn("do not rise", self.say("next")[1])
        with open(p, "w") as f: f.write("\n".join(s[:-1] + [s[-1].replace(s[-1].split(",")[1], "nan")]) + "\n")
        self.assertIn("not finite", self.say("next")[1])

    def test_gate(self):
        p = self.t + "/a07_gate.csv"
        for q, code in ((dict(), 0), (dict(chi=0.09), 1), (dict(area=0.003), 1), (dict(end=12.0), 2)): other(p, **{"end": 24.0, **q}); self.assertEqual(self.say("gate")[0], code, q)

    def test_version(self):
        for e, code in ((0.0, 0), (1e-4, 0), (3e-4, 1)):
            with open(self.t + "/roemer_a05_h010.csv", "w") as f: f.write(f"t,phi\n97.6,0.0017\n99.2,{J.CHECK9 * (1 + e)}\n")
            self.assertEqual(self.say("version")[0], code)


class Settings(unittest.TestCase):
    def read(self, name):
        with open(f"{RUNS}/{name}.txt") as f: return dict(q.strip().split(" = ", 1) for q in f if " = " in q)
    def differs(self, a, b): a, b = self.read(a), self.read(b); return {k for k in a.keys() | b.keys() if a.get(k) != b.get(k)}
    def test_files_are_those_of_the_script(self):
        for n in M.RUNS:
            with open(f"{RUNS}/{n}.txt") as f: self.assertEqual(f.read(), M.text(n))
    def test_only_what_the_plan_names(self):
        self.assertEqual(self.differs("a05_coarse", "a07_coarse"), {"kerr_spin"}); self.assertEqual(self.differs("a05_fine", "a07_fine"), {"kerr_spin", "checkpoint_interval"})
        self.assertEqual(self.differs("a07_fine", "a07_finest"), {"N_full"}); self.assertEqual(self.differs("a07_coarse", "a07_gate"), {"stop_time"})
    def test_roemer(self):
        def flat(d, at=""):
            for k, v in (d.items() if isinstance(d, dict) else enumerate(d)):
                if isinstance(v, dict) or (isinstance(v, list) and v and isinstance(v[0], dict)): yield from flat(v, f"{at}{k}.")
                else: yield at + str(k), v
        r = {}
        for n in ("roemer_a05_h010", "roemer_a07_h010", "roemer_a07_h0067"):
            with open(f"{RUNS}/{n}.toml", "rb") as f: r[n] = dict(flat(tomllib.load(f)))
        diff = lambda a, b: {k for k in r[a].keys() | r[b].keys() if r[a].get(k) != r[b].get(k)}
        self.assertEqual(diff("roemer_a05_h010", "roemer_a07_h010"), {"initial_data.kerr_a", "scalar_gauss_bonnet.switch_off", "excision.0.radius", "evolution.t_end"})
        self.assertEqual(diff("roemer_a07_h010", "roemer_a07_h0067"), {"grid.spacing", "grid.points"})
        inner, outer = r["roemer_a07_h010"]["scalar_gauss_bonnet.switch_off"]; horizon = 1 + 0.51**0.5
        self.assertAlmostEqual(horizon - outer, 1 + 0.75**0.5 - 1.7, 2); self.assertGreater(inner, r["roemer_a07_h010"]["excision.0.radius"])


if __name__ == "__main__": unittest.main()
