"""How far one damped wave, fitted by ../judge.py, errs on invented data: fundamental + overtone (strength R at the peak, 12 phases) + noise. No result of the solver is read.
Prints the window after the peak, R, the noise (both relative to the fundamental at the peak) and the largest errors in per cent."""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import judge

rng = np.random.default_rng(1)
for lo, hi in ((10, 40), (15, 45), (20, 50)):
    t = np.arange(lo, hi + 0.01, 0.25)
    for strength in (1, 3, 5):
        for noise in (0, 1e-3, 3e-3):
            worst = [0.0, 0.0]
            for phase in np.linspace(0, 2 * np.pi, 12, endpoint=False):
                y = np.exp(-judge.GAMMA * t) * np.cos(judge.OMEGA * t) + strength * np.exp(-0.2739 * t) * np.cos(0.3467 * t + phase) + noise * rng.normal(size=len(t))
                w, g = judge.fit(t, y)
                worst = [max(worst[0], abs(w / judge.OMEGA - 1)), max(worst[1], abs(g / judge.GAMMA - 1))]
            print(f"{lo}-{hi} R={strength} noise={noise}: {100 * worst[0]:.2f} {100 * worst[1]:.2f}")
