"""The judge on made-up data: python3 -B test_judge.py (needs h5py)"""
import contextlib
import io
import os
import tempfile

import h5py
import numpy as np

import judge

T = np.arange(0, 1001, 10.0)


def run(error, stop=1000, drop=None):
    """error(points, A, rho, t) = the largest error of g_xx; the sign alternates, so that Max and Min both matter."""
    with tempfile.TemporaryDirectory() as d:
        for p in judge.SETS:
            for a in judge.AMPLITUDES:
                for r in judge.RHOS:
                    n = f"{d}/p{p}_a{a}_rho{r}"
                    os.makedirs(n)
                    t = T[T <= (stop if (a, r) == ("0.1", 1) else 1000)]
                    e, up = error(p, float(a), r, t), (np.arange(len(t)) % 2 == 0)
                    with h5py.File(f"{n}/GhGaugeWave1DReductions.h5", "w") as f:
                        s = f.create_dataset("Errors.dat", data=np.c_[t, 0 * t, np.where(up, e, e / 3), -0 * t, np.where(up, -e / 3, -e)])
                        s.attrs["Legend"] = ["Time", "Max(Error(SpacetimeMetric)_tt)", "Max(Error(SpacetimeMetric)_xx)", "Min(Error(SpacetimeMetric)_tt)", "Min(Error(SpacetimeMetric)_xx)"]
        if drop:
            os.remove(f"{d}/{drop}/GhGaugeWave1DReductions.h5")
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            code = judge.main(d)
        return code, out.getvalue()


ours = judge.ours()
same = lambda p, a, r, t: np.array([ours[f"{a:g}", r][int(x)] for x in t])
code, text = run(same)
print(text)
assert code == 0 and "ANSWER: alike" in text and "22.7 (at 1000)" in text and "order 4.00" in text      # check 8's own verdict, from its own data
code, text = run(lambda p, a, r, t: 1e-3 * a * (t / 1000) / r**4)
assert code == 0 and "ANSWER: ours alone" in text and "MISSED" not in text
code, text = run(lambda p, a, r, t: 1e-1 * a * (t / 1000) ** 2 / r**4)
assert "ANSWER: same kind of growth, smaller" in text and "power of t 2.00" in text
code, text = run(lambda p, a, r, t: 1e-3 * a * (t / 1000) / r**4, stop=700)
assert "ANSWER: alike" in text and "does not reach 1000" in text
code, text = run(lambda p, a, r, t: same(p, a, r, t) if p == 4 else 1e-3 * a * (t / 1000) / r**6)
assert "the two sets differ (alike / ours alone): no conclusion" in text and "above 4.5" in text
code, text = run(same, drop="p6_a0.1_rho4")
assert code == 2 and "not there" in text and "ANSWER" not in text
print("the judge does what the plan says")
