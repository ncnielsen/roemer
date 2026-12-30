"""The judge on made-up data in both codes' formats: python3 -B test_judge.py (needs h5py)"""
import contextlib
import io
import os
import tempfile

import h5py
import numpy as np

import judge


def run(stop=lambda code, s, g: 52.0, level=lambda code, s, g, t: 1e-4 + 0 * t, mass=lambda code, s, g: 1.0, nan=False, lost=None, drop=None):
    with tempfile.TemporaryDirectory() as d:
        os.makedirs(f"{d}/roemer")
        for code in judge.READ:
            for s in judge.SPEEDS:
                for g in judge.GRIDS:
                    t = np.arange(0, min(stop(code, s, g), 50.0 if code == "spectre" else 52.0) + 0.1, 0.5)
                    c, m = level(code, s, g, t), 0 * t + mass(code, s, g)
                    if nan and stop(code, s, g) < 50:
                        c[-1] = np.nan
                    seen = t < (lost or 1e9)
                    p = judge.path(d, code, s, g)
                    os.makedirs(os.path.dirname(p), exist_ok=True)
                    with h5py.File(p, "w") as f:
                        if code == "spectre":
                            for name, legend, y in (("Near", ["Time", "NumberOfPoints", "Volume", "L2IntegralNorm(PointwiseL2Norm(GaugeConstraint))"], np.c_[t, t, t, c][::-1]),
                                                    ("ApparentHorizon", ["Time", "Area", "IrreducibleMass", "ChristodoulouMass"], np.c_[t, t, m, m + 9][seen])):
                                f.create_dataset(name + ".dat", data=y).attrs["Legend"] = legend
                        else:
                            f["constraints/t"], f["constraints/gh_constraint"] = t, c
                            f["horizon/t"], f["horizon/found"], f["horizon/irreducible_mass"] = t, 1.0 * seen, m * seen
        if drop:
            os.remove(f"{d}/{drop}")
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            code = judge.main(d)
        return code, out.getvalue()


late = lambda who: lambda code, s, g: 15.0 if (code in who and s == "v1" and g == "fine") else 52.0
code, text = run()
assert code == 0 and "ANSWER: BOTH STAND" in text and "MISSED" not in text, text
code, text = run(late(["roemer"]), nan=True)
assert "ANSWER: SpECTRE STANDS, ROEMER DOES NOT" in text and "MISSED ends at 14.5M" in text, text
assert "ANSWER: ROEMER STANDS, SpECTRE DOES NOT" in run(late(["spectre"]))[1]
assert "ANSWER: BOTH FAIL" in run(late(["spectre", "roemer"]))[1]
assert "NO ANSWER: the hole at rest does not stand in Roemer\n" in run(lambda c, s, g: 30.0 if c == "roemer" and s == "rest" else 52.0)[1]
assert "NO ANSWER: the hole at rest does not stand in SpECTRE and Roemer" in run(lost=30.0)[1]                                     # both lose the horizon
assert "does not stand in SpECTRE\n" in run(mass=lambda c, s, g: 1.06 if (c, s) == ("spectre", "rest") else 1.0)[1]
code, text = run(level=lambda c, s, g, t: 1e-6 * np.exp(t / 10) if (c, s) == ("roemer", "v05") else 1e-6 + 0 * t)                 # finite to the end, but growing
assert "SpECTRE STANDS, ROEMER DOES NOT" in text and text.count("(MISSED)") == 2, text
assert "fails on the coarse grid only at v1" in run(lambda c, s, g: 20.0 if (c, s, g) == ("roemer", "v1", "coarse") else 52.0)[1]
code, text = run(drop="roemer/v05_fine.h5")
assert code == 2 and "ANSWER" not in text
print("the judge does what the plan says")
