"""The other tool's extrapolation to infinity: theirs.py FOLDER OURS.csv|- OMEGA0 OUT     (needs kuibit 1.6.1)

Only calls the tool; runs in an environment of its own and is no part of our software. Writes OUT_matched_o1.csv, OUT_matched_o2.csv and OUT_own_o2.csv."""
import sys

import numpy as np
from kuibit.cactus_waves import GravitationalWavesDir
from kuibit.simdir import SimDir

import common

folder, ours, omega0, out = sys.argv[1], sys.argv[2], float(sys.argv[3]), sys.argv[4]
waves = GravitationalWavesDir(SimDir(folder))
R = np.array(waves.radii)
assert len(R) == 3 and np.allclose(R, [common.areal(r) for r in common.RADII], atol=1e-9), R
if ours == "-":
    u = np.arange(-common.tortoise(R[0]) + 0.5, 250 - common.tortoise(R[-1]) - 0.5)
else:
    u = common.read(ours)[0]                                                              # the retarded times of our table
for name, order, args, more in (("matched_o1", 1, (), {}), ("matched_o2", 2, (), {}), ("own_o2", 2, (0.1,), {"window_function": "tukey"})):
    h = {(l, m): np.asarray(waves.extrapolate_strain_lm_to_infinity(l, m, 2 * np.pi / omega0, R, u, *args, mass=common.MASS, order=order, **more).y) for l, m in common.MODES}
    common.save(f"{out}_{name}.csv", u, h)
