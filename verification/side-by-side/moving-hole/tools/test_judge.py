"""The judge on made-up data: python3 -B test_judge.py (needs h5py)"""
import contextlib
import io
import os
import tempfile

import h5py
import numpy as np

import judge


def run(level=lambda s, g, t: (1e-4 if g == "coarse" else 1e-6) * (1 + 0 * t), stop=lambda gauge, s, g: 50, mass=1.0, drop=None, nan=False):
    with tempfile.TemporaryDirectory() as d:
        for gauge in judge.GAUGES:
            for s in judge.SPEEDS:
                for g in judge.GRIDS:
                    n = f"{d}/{gauge}_{s}_{g}"
                    os.makedirs(n)
                    t = np.arange(0, stop(gauge, s, g) + 0.1, 0.5)
                    c = level(s, g, t)
                    if nan and stop(gauge, s, g) < 50:
                        c[-1] = np.nan
                    with h5py.File(f"{n}/Reductions.h5", "w") as f:
                        for name, legend, y in (("Near", ["Time", "NumberOfPoints", "Volume", "L2IntegralNorm(PointwiseL2Norm(GaugeConstraint))"], np.c_[t, t, t, c][::-1]),
                                                ("ApparentHorizon", ["Time", "Area", "ChristodoulouMass"], np.c_[t, t, 0 * t + mass])):
                            f.create_dataset(name + ".dat", data=y).attrs["Legend"] = legend
        if drop:
            os.remove(f"{d}/{drop}/Reductions.h5")
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            code = judge.main(d)
        return code, out.getvalue()


code, text = run()
assert code == 0 and text.count("ours alone") == 2 and "MISSED" not in text, text
code, text = run(stop=lambda q, s, g: 15 if (q, s, g) == ("harmonic", "v1", "fine") else 50, nan=True)
assert "ANSWER, harmonic gauge: alike" in text and "ANSWER, damped gauge: ours alone" in text and "MISSED stops at 15.0M" in text, text
assert "not resolved" in run(stop=lambda q, s, g: 39 if (s, g) == ("v1", "coarse") else 50)[1]
assert "no answer: the hole at rest" in run(stop=lambda q, s, g: 30 if g == "fine" else 50)[1]
assert "unclear" in run(level=lambda s, g, t: 1e-6 * np.exp(t / 10) * (1 if g == "coarse" else 0.1))[1]
assert "unclear" in run(level=lambda s, g, t: 1e-6 + 0 * t)[1]
assert "unclear" in run(mass=1.02)[1]
code, text = run(drop="damped_v05_fine")
assert code == 2 and "ANSWER, damped" not in text and "ANSWER, harmonic" in text
print("the judge does what the plan says")
