"""Record and judge on made-up data: python3 -B test_judge.py (needs h5py, not the other tool)"""
import contextlib
import io
import os
import subprocess
import sys
import tempfile

import h5py
import numpy as np
from scipy.interpolate import CubicSpline

import common
import judge
import record

u = np.arange(-35.0, 192.0)
exact = {k: v[0] for k, v in record.made_up(u).items()}
E0, J0 = common.energy_and_momentum(u, exact)
w = 0.35                                                    # one mode alone, against the formula: E = w^2 A^2 sqrt(pi) s (1 + 1/(2 w^2 s^2)) / 16 pi, J = E m / w to first order
E1, J1 = common.energy_and_momentum(u, {(2, 2): exact[2, 2]})
assert abs(E1 / (0.05**2 * np.sqrt(np.pi) * 14 * (w**2 + 1 / 2 / 14**2) / 16 / np.pi) - 1) < 1e-3 and abs(J1 / (2 * w * 0.05**2 * np.sqrt(np.pi) * 14 / 16 / np.pi) - 1) < 1e-3


def table(path, E, J):
    """A strain with this E and J: the modes (2, 2) and (2, -2) of the made-up wave, scaled."""
    up, down = (common.energy_and_momentum(u, {k: exact[k]}) for k in ((2, 2), (2, -2)))
    # (2, -2) turns the other way in the made-up wave, so both modes carry J > 0; the conjugate gives J < 0
    back = np.conj(exact[2, -2])
    b = common.energy_and_momentum(u, {(2, -2): back})
    x = np.linalg.solve([[up[0], b[0]], [up[1], b[1]]], [E, J])
    assert min(x) > 0, x
    common.save(path, u, {k: exact[2, 2] * x[0] ** 0.5 if k == (2, 2) else back * x[1] ** 0.5 if k == (2, -2) else 0 * u + 0j for k in common.MODES})


def run(theirs, gate=0.0, drop=None):
    with tempfile.TemporaryDirectory() as d:
        common.save(f"{d}/made-up_matched_o2.csv", u, {k: y * (1 + gate) for k, y in exact.items()})
        for r in ("r1", "r1f"):
            for o, x in ((1, (0.0362, 0.1554)), (2, (0.0371, 0.1367))):
                table(f"{d}/ours_{r}_o{o}.csv", *x)
                table(f"{d}/{r}_matched_o{o}.csv", *theirs(x))
            table(f"{d}/{r}_own_o2.csv", 0.035, 0.14)
        if drop:
            os.remove(f"{d}/{drop}.csv")
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            code = judge.main(d)
        return code, out.getvalue()


judge.PUBLISHED["J"] = (0.132, 0.0063)                       # made-up waves of this frequency cannot carry 0.232 at this energy
code, text = run(lambda x: (x[0] + 2e-4, x[1] + 1e-3))
assert code == 0 and "ANSWER (M/48): alike" in text and "ours 0.03620 OUTSIDE" in text, text
assert "ours alone" in run(lambda x: (0.0351, 0.133))[1]
assert "both miss, but not alike" in run(lambda x: (x[0] + 2e-3, x[1]))[1]
code, text = run(lambda x: x, gate=0.01)
assert code == 1 and "NOT PASSED" in text and "ANSWER" not in text
assert run(lambda x: x, drop="r1f_own_o2")[0] == 2
with tempfile.TemporaryDirectory() as d:                     # the made-up record: extrapolated here by a fit of order 2, it gives the wave at infinity
    subprocess.run([sys.executable, "-B", "record.py", "made-up", f"{d}/sim"], check=True, cwd=os.path.dirname(os.path.abspath(__file__)))
    with h5py.File(f"{d}/sim/mp_Psi4.h5") as f:
        assert len(f) == 63
        R = [common.areal(r) for r in common.RADII]
        t = np.arange(-20.0, 180.0)
        y = [CubicSpline(*f[f"l2_m2_r{q:.10f}"][:, :2].T)(t + common.tortoise(q)) * q for q in R]
        fit = np.linalg.solve(np.vander(1 / np.array(R), 3, increasing=True), np.array(y))[0]
        worst = abs(fit - record.made_up(t)[2, 2][1].real).max() / abs(fit).max()
        print(f"made-up record: Psi4 at infinity by a fit of order 2 is off by {worst:.1e}")
        assert worst < 0.01
        k = 2 * np.pi * np.fft.fftfreq(251)                  # the other tool's order of work, written here from its documentation: strain on each sphere first, then the fit
        k = np.where(abs(k) < 0.02, np.where(k < 0, -0.02, 0.02), k)
        h = []
        for q in R:
            g = f[f"l2_m2_r{q:.10f}"][:]
            h.append(CubicSpline(g[:, 0], np.fft.ifft(-np.fft.fft(g[:, 1] + 1j * g[:, 2]) / k**2) * q)(t + common.tortoise(q)))
        fit = np.linalg.solve(np.vander(1 / np.array(R), 3, increasing=True), np.array(h))[0]
        worst = abs(fit - record.made_up(t)[2, 2][0]).max() / 0.05
        print(f"the same, strain: off by {worst:.1e}, the gate allows {judge.GATE:.0e}")
        assert worst < judge.GATE
print("record and judge do what the plan says")
