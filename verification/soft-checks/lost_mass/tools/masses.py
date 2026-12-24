#!/usr/bin/env python3
"""The change of the rest mass (%) of every lost-mass run at t = 0, 5, …, 100: masses.py FOLDER."""
import glob
import os
import sys
import h5py
import numpy as np

runs = {}
for f in sorted(glob.glob(sys.argv[1] + "/*.bud")):
    a = np.loadtxt(f, ndmin=2)
    runs[os.path.basename(f)[:-4]] = a[:, 0], a[:, 1]
for f in sorted(glob.glob(sys.argv[1] + "/*.h5")):
    h = h5py.File(f)
    runs[os.path.basename(f)[:-3]] = h["fluid/t"][:], h["fluid/rest_mass"][:]
print("t " + " ".join(runs))
for t in range(0, 101, 5):
    print(t, " ".join(f"{100 * (m[np.argmin(abs(x - t))] / m[0] - 1):.5f}" for x, m in runs.values()))
