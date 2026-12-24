"""Tests of read_einstein_toolkit.py on a made-up output: python3 test_reader.py"""
import os
import tempfile
import unittest

import numpy as np

import read_einstein_toolkit as et
import tracer as tr


class Reader(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        rng = np.random.default_rng(3)
        self.v = {f: rng.normal(size=(3, 10)) for f in et.FIELDS.values()}
        for f, v in self.v.items():
            self.put(f, v)

    def tearDown(self):
        self.tmp.cleanup()

    def put(self, field, v, spoil=0.0):
        with open(f"{self.tmp.name}/{field}.x.asc", "w") as f:
            f.write("# made up\n\n")
            for k in range(3):
                for i in range(16):
                    x = float(v[k, (i - 3) % 10]) + (spoil if i == 15 else 0)
                    f.write(f"{k}\t{i} 3 3\t{0.5 * k!r}\t{0.1 * (i - 3)!r} 0 0\t{x:.17g}\n")
                f.write("\n")

    def test_every_field_to_the_last_bit(self):
        out = self.tmp.name + "/states"
        et.main(self.tmp.name, out, "0.02")
        for k in range(3):
            head, v = tr.read(f"{out}/{k:06}.state")
            self.assertEqual((head["points"], head["time"], head["spacing"][0], head["settings"]["dissipation"]), ([10, 1, 1], 0.5 * k, 0.1, "0.02"))
            self.assertNotIn("Theta", head["fields"])
            for i, name in enumerate(head["fields"]):
                theirs = self.v[et.FIELDS[name]][k]
                self.assertTrue(np.array_equal(v[:, 0, 0, i], np.exp(-4 * theirs) if name == "chi" else theirs), name)

    def test_refused(self):
        self.put("trK", self.v["trK"], spoil=1e-15)                  # a copy that is not its point
        with self.assertRaises(SystemExit):
            et.main(self.tmp.name, self.tmp.name + "/s")
        v = self.v["trK"].copy()
        v[1, 4] = np.nan
        self.put("trK", v)
        with self.assertRaises(SystemExit):
            et.main(self.tmp.name, self.tmp.name + "/s")


if __name__ == "__main__":
    unittest.main()
