"""The judge on made-up curves with known answers: python3 test_judge.py"""
import os, subprocess, sys, tempfile
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [H, os.path.join(H, "../../tools")]
import judge, made_up
from centre import centre

R0, MS = 1.28e-3, judge.MS
def run(folder, name, h, drift, end, tag="out2", wobble=0.0):
    t = np.arange(0, end + 1e-9, 5.0); made_up.write(os.path.join(folder, name), h, t, R0 * (1 - drift * t / 1000 + wobble * np.sin(t)), tag)
def out(folder, *more): return subprocess.run([sys.executable, os.path.join(H, "judge.py"), folder, *more], capture_output=True, text=True, check=True).stdout

with tempfile.TemporaryDirectory() as d:
    run(d, "m0375", 0.375, 0.05, 1000); run(d, "m025", 0.25, 0.05, 20); run(d, "o0375", 0.375, 0.002, 1000); run(d, "o025", 0.25, 0.002, 20); run(d, "c1", 0.5, 0.12, 1000, "out6")
    t, r = centre(os.path.join(d, "m0375"), 0.375); assert abs(r / (R0 * (1 - 0.05 * t / 1000)) - 1).max() < 1e-12
    b, c = judge.late(t, r); u = t * MS                         # by hand: a straight line, its last time before 4.9 ms and its mean
    assert abs(b - 0.05 * t[u <= 4.9][-1] / 1000) < 1e-12 and abs(c - 0.05 * t[(u >= 3.5) & (u <= 4.9)].mean() / 1000) < 1e-12
    o = out(d, "--c1", os.path.join(d, "c1")); print(o)
    assert "Roemer's settings: FAILED" in o and "its own settings: PASSED" in o and "5b SHARED, 5c SHARED: SHARED" in o
    run(d, "m0375", 0.375, 0.004, 1000); assert "5b OURS, 5c OURS: OURS" in out(d)
    run(d, "m0375", 0.375, 0.012, 1000); assert "IN PART" in out(d)
    run(d, "m0375", 0.375, 0.05, 900); assert subprocess.run([sys.executable, os.path.join(H, "judge.py"), d], capture_output=True).returncode != 0   # too short: refused
print("all as planted")
