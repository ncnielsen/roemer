"""The judge on made-up data in both codes' formats: python3 -B test_judge.py (needs h5py)"""
import contextlib
import io
import os
import tempfile

import h5py
import numpy as np

import judge


def run(stop=lambda c, s, g: 50.4, metric=lambda c, s, g, t: (1e-3 if g == "coarse" else 1e-4) + 0 * t, constraint=lambda c, s, g, t: (1e-3 if g == "coarse" else 1e-4) + 0 * t,
        mass=lambda c, s, g: 1.0, slip=lambda c, s, g: 0.0, nan=False, lost=None, drop=None, gate=False, named=True, wrong=1e-15):
    judge.ROEMER_METRIC_ERROR = ("exact", "metric_error") if named else None
    with tempfile.TemporaryDirectory() as d:
        os.makedirs(f"{d}/roemer")
        for code in judge.READ:
            for s, v in judge.SPEEDS.items():
                for g in judge.GRIDS:
                    t = np.arange(0, min(stop(code, s, g), 50.0 if code == "spectre" else 50.4) + 0.01, 0.5 if code == "spectre" else 0.4)
                    c, e, m, x = constraint(code, s, g, t), metric(code, s, g, t), 0 * t + mass(code, s, g), v * t + slip(code, s, g) * t / 50
                    e = np.where(t > 0, e, wrong) if code == "spectre" else e
                    if nan and t[-1] < 49:
                        c[-1] = np.nan
                    seen = t < (lost or 1e9)
                    p = judge.path(d, code, s, g)
                    os.makedirs(os.path.dirname(p), exist_ok=True)
                    with h5py.File(p, "w") as f:
                        if code == "spectre":
                            for name, legend, y in (("Near", ["Time", "NumberOfPoints", "Volume", "L2IntegralNorm(PointwiseL2Norm(GaugeConstraint))", "L2IntegralNorm(Error(SpacetimeMetric))"], np.c_[t, t, t, c, e][::-1]),
                                                    ("ApparentHorizon", ["Time", "Area", "IrreducibleMass", "ChristodoulouMass"], np.c_[t, t, m, m + 9][seen]),
                                                    ("ControlSystems/Translation/x", ["Time", "FunctionOfTime", "dtFunctionOfTime"], np.c_[t, x, 0 * t])):
                                f.create_dataset(name + ".dat", data=y).attrs["Legend"] = legend
                        else:
                            f["constraints/t"], f["constraints/gh_constraint"], f["exact/t"], f["exact/metric_error"] = t, c, t, e
                            f["horizon/t"], f["horizon/found"], f["horizon/irreducible_mass"], f["horizon/x"] = t, 1.0 * seen, m * seen, x * seen
        if drop:
            os.remove(f"{d}/{drop}")
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            code = judge.main(d, gate)
        return code, out.getvalue()


late = lambda who, s0="v1": lambda c, s, g: 15.0 if (c in who and s == s0 and g == "fine") else 50.4
flat = lambda t, g: (1e-3 if g == "coarse" else 1e-4) + 0 * t
code, text = run()
assert code == 0 and "ANSWER: BOTH STAND" in text and "MISSED" not in text, text
code, text = run(late(["roemer"]), nan=True)
assert "ANSWER: SpECTRE STANDS, ROEMER DOES NOT" in text and "MISSED ends at 14.4M" in text, text
assert "ANSWER: ROEMER STANDS, SpECTRE DOES NOT" in run(late(["spectre"]))[1]
assert "ANSWER: BOTH FAIL" in run(late(["spectre", "roemer"]))[1]
assert "NO ANSWER: the hole at rest, or the start, does not stand in Roemer\n" in run(late(["roemer"], "rest"))[1]
assert "NO ANSWER: the hole at rest, or the start, does not stand in SpECTRE and Roemer" in run(lost=30.0)[1]                                    # both lose the horizon
assert "or the start, does not stand in SpECTRE\n" in run(mass=lambda c, s, g: 1.02 if (c, s) == ("spectre", "rest") else 1.0)[1]
assert "SpECTRE STANDS, ROEMER DOES NOT" in run(slip=lambda c, s, g: 0.2 if (c, s) == ("roemer", "v1") else 0.05)[1]             # the hole runs ahead
grow = lambda c, s, g, t: flat(t, g) * (np.exp(t / 10) if (c, s) == ("roemer", "v1") else 1 + t / 5)                               # growing in proportion to time is allowed
assert "SpECTRE STANDS, ROEMER DOES NOT" in run(metric=grow)[1] and "SpECTRE STANDS, ROEMER DOES NOT" in run(constraint=grow)[1]
first = lambda c, s, g, t: (1e-3 if g == "coarse" or (c, s) != ("roemer", "v1") else 5e-4) * (1 if g == "coarse" else 0.1 if (c, s) != ("roemer", "v1") else 1) + 0 * t
code, text = run(metric=first)                                                                                                     # half the error on half the spacing is not enough
assert "SpECTRE STANDS, ROEMER DOES NOT" in text and "coarse over fine, metric: 2.0 (MISSED)" in text, text
assert "BOTH STAND" in run(constraint=first)[1]                                                                                    # the constraint's fall is then reported only
code, text = run(metric=first, named=False)
assert "BOTH STAND" in text and "judged in neither" in text, text
assert "SpECTRE STANDS, ROEMER DOES NOT" in run(constraint=first, named=False)[1]
assert "BOTH STAND" in run(metric=lambda c, s, g, t: 1e-9 * np.exp(t / 10))[1]                                                     # below the floor nothing is judged
assert "only the coarse grid does not stand" in run(lambda c, s, g: 20.0 if (c, s, g) == ("roemer", "v1", "coarse") else 50.4)[1]
assert "or the start, does not stand in SpECTRE\n" in run(wrong=1e-8)[1]
code, text = run(drop="roemer/v1_fine.h5")
assert code == 2 and "ANSWER" not in text
code, text = run(late(["roemer"], "rest"), gate=True)
assert code == 0 and "GATE: spectre passes; roemer does not pass" in text and " v1 " not in text, text
print("the judge does what the plan says")
