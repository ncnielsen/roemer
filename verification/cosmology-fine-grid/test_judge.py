"""Tests of judge.py on invented numbers: python3 -m unittest test_judge.py"""
import json, os, tempfile, unittest
import judge

class Judge(unittest.TestCase):
    def test_limits(self):
        for ratios, passed in [((0.54, 0.84), True), ((0.4996, 0.7813), True), ((0.5804, 0.8987), True), ((0.4994, 0.84), False), ((0.54, 0.7811), False), ((0.54, 0.8989), False), (None, False)]:
            self.assertEqual(judge.verdict(ratios)[1], passed, ratios)

    def test_the_blind_check_gives_its_known_verdict(self):
        self.assertAlmostEqual(judge.AT_256[0], 0.4113, 4); self.assertAlmostEqual(judge.AT_256[1], 0.6692, 4)
        self.assertFalse(judge.verdict(judge.AT_256)[1])

    def test_order(self):
        for p in (1.0, 2.0, 4.0):
            r = [0.6 - 1e3 * n**-p for n in (256, 384, 512)]
            self.assertAlmostEqual(judge.order(*r), p, 6)
        self.assertIsNone(judge.order(0.4, 0.5, 0.45))

    def test_refusals(self):
        with tempfile.TemporaryDirectory() as d:
            with self.assertRaises(judge.Refused): judge.report(d)
            with open(os.path.join(d, "COMMIT"), "w") as f: f.write("0123456789ab\n")
            with self.assertRaises(judge.Refused): judge.judge(d)       # no output
            with open(os.path.join(d, "judgement.json"), "w") as f: json.dump({}, f)
            with self.assertRaisesRegex(judge.Refused, "judged already"): judge.judge(d)

if __name__ == "__main__": unittest.main()
