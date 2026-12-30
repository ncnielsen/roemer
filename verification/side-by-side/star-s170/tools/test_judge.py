"""Tests on invented data: python3 test_judge.py"""
import contextlib, io, os, tempfile, unittest
import judge as J


class T(unittest.TestCase):
    def run_(self, masses, mini=0.395, drop=None):
        with tempfile.TemporaryDirectory() as t:
            for n, m, w in (("mini", mini, 0.971), *((n, m, 0.439) for n, m in zip(("s170_1", "s170_2", "s170_wide"), masses))):
                if n != drop:
                    with open(os.path.join(t, n + ".csv"), "w") as f: f.write(f"amplitude,sigma,length,points,mass,adm_mass,frequency,radius\n0.17,0.2,2048,1000000,{m},{m},{w},4\n")
            o = io.StringIO()
            with contextlib.redirect_stdout(o): c = J.main(t)
            return c, o.getvalue().strip().splitlines()[-1]
    def test_with_roemer(self): self.assertEqual(self.run_((0.713057, 0.713056, 0.713056)), (0, "word: with Roemer, not with the printed 0.7134"))
    def test_with_print(self): self.assertEqual(self.run_((0.71338, 0.71339, 0.71339)), (0, "word: with the printed 0.7134, not with Roemer"))
    def test_neither(self): self.assertIn("neither", self.run_((0.7132, 0.7132, 0.7132))[1])
    def test_rough(self): self.assertIn("own error", self.run_((0.7132, 0.713056, 0.713056))[1])
    def test_unfit_and_missing(self): self.assertEqual(self.run_((0.713, 0.713, 0.713), mini=0.4)[0], 1); self.assertEqual(self.run_((0.713, 0.713, 0.713), drop="s170_2")[0], 2)


if __name__ == "__main__": unittest.main()
