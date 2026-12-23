"""Merger time, frequency and amplitude of one or more runs by the method fixed in ../plan_series.md (before the runs).

usage: python3 merger_marks.py RUN.h5 [RUN.h5 ...]      (h5py, numpy, scipy)
The (2,2) strain from psi4 at r = 400 by fixed-frequency integration, cut-off 0.75 of the data set's initial frequency; the
record is cut at t = 2800 and its last 150 are ramped to zero by a cosine, because an abrupt end rings through the whole
record. The scatter is the range over record ends 2600 to 3500 (as far as the run goes)."""
import os, sys
import h5py
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import *

END, RAMP, R_EX, CUT = 2800.0, 150.0, 400.0, 0.75


def measure(path, end):
    with h5py.File(path, "r") as f:
        t, p = psi4(f, R_EX)
    k = t <= end
    t, p = t[k], p[k] * (0.5 - 0.5 * np.cos(np.pi * np.clip((t[k][-1] - t[k]) / RAMP, 0, 1)))
    t, h = ffi(t, p, CUT * OMEGA_INIT)
    R, rs = rstar(R_EX)
    u = t - rs
    um, am = peak(u, np.abs(h), 1000, 1800)
    om = CubicSpline(u, phase(h)).derivative()(um)
    return um * TSUN * 1e3, om / (2 * np.pi * TSUN), R * am / MBIN


for path in sys.argv[1:]:
    with h5py.File(path, "r") as f:
        last = f["waves"]["t"][-1]
    if last < END:
        print(f"{path}: ends at t = {last:.0f}, before {END:.0f}: not measured"); continue
    v = measure(path, END)
    s = np.array([measure(path, e) for e in (2600, 2800, 3000, 3300, 3500) if e <= last + 8])
    print(f"{path}: merger {v[0]:.3f} ms ({s[:, 0].min():.3f} to {s[:, 0].max():.3f}), {v[1]:.0f} Hz ({s[:, 1].min():.0f} to "
          f"{s[:, 1].max():.0f}), amplitude {v[2]:.4f} ({s[:, 2].min():.4f} to {s[:, 2].max():.4f})")
