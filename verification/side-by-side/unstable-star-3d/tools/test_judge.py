"""The judge on made-up curves with known maxima: python3 test_judge.py"""
import os, subprocess, sys, tempfile
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [H, os.path.join(H, "../../tools")]
import judge, made_up

def curve(seven, end=900):
    """A density with maxima of the given heights at 1.1 ms and after the given intervals, 0.05 between them, 1 at the start."""
    t = np.arange(0, end + 1e-9, 2.0); u = t * judge.base.MS; m = 1.1 + np.r_[0, np.cumsum(seven[:3])]
    r = np.maximum(np.exp(-(u / 0.15) ** 2), 0.05)
    for a, b in zip(m, seven[3:]): r = np.maximum(r, b - (b - 0.05) * ((u - a) / 0.3) ** 2)
    return t, 7.993e-3 * r
def out(d): return subprocess.run([sys.executable, os.path.join(H, "judge.py"), d], capture_output=True, text=True, check=True).stdout
def put(d, name, h, seven, **k): made_up.write(os.path.join(d, name), h, *curve(seven, **k), levels=4)

with tempfile.TemporaryDirectory() as d:
    put(d, "m025", 0.25, judge.MEAN + 0.01); put(d, "m020", 0.20, judge.MEAN)
    v, _ = judge.seven(os.path.join(d, "m020"), 0.20); assert abs(v - judge.MEAN).max() < 2e-3, v - judge.MEAN
    o = out(d); print(o); assert "Roemer's settings: PASSED" in o and "THE HEIGHTS: OURS" in o and "its own settings: no pair" in o
    put(d, "m025", 0.25, judge.OURS[0.25]); put(d, "m020", 0.20, judge.OURS[0.20]); o = out(d); print(o); assert "NOT RESOLVED" in o and "THE HEIGHTS: SHARED" in o
    half = judge.MEAN.copy(); half[5:] = judge.OURS[0.20][5:]; put(d, "m025", 0.25, half); put(d, "m020", 0.20, half); o = out(d); assert "FAILED" in o and "THE HEIGHTS: IN PART" in o
    put(d, "m020", 0.20, judge.MEAN, end=500); assert "without four maxima" in out(d)
print("all as planted")
