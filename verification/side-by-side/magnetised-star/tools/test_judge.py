"""The energies against exact changes, and the judge on made-up series: python3 test_judge.py"""
import csv, os, subprocess, sys, tempfile
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H)
import energy, judge

def state(n, L=6.0):
    """A field sqrt(g) B = curl(A), a velocity and a curved metric at rest, all smooth and gone at the edge."""
    h = 2 * L / n; c = (np.arange(n) + 0.5) * h - L; x, y, z = np.meshgrid(c, c, c, indexing="ij"); r2 = x * x + y * y + z * z
    one, o = np.ones_like(x), np.zeros_like(x); p4 = (1 + 0.2 * np.exp(-r2 / 9)) ** 4
    g = np.stack([p4 * (1 + 0.1 * np.exp(-r2 / 4)), 0.05 * p4 * np.exp(-r2 / 4), o, p4, o, p4 * one]); alpha = 1 - 0.3 * np.exp(-r2 / 9)
    f = np.exp(-r2 / 2); A = np.stack([-y * f, x * f, 0.3 * x * f]); v = np.stack([0.1 * y * f, 0.2 * z * f, -0.1 * x * f + 0.05 * f])
    return h, c, alpha, g, A, v

err = []
for n in (24, 48, 96):                                       # dA/dt = alpha v x B (densitised): the change of E_alpha must be -P
    h, c, alpha, g, A, v = state(n); s = energy.root(g); B = energy.curl(A, h) / s
    dA = alpha * energy.cross(v, s * B); e = lambda k: energy.energies(h, alpha, g, energy.curl(A + k * dA, h) / s, v)[1].sum()
    err.append(abs((e(1e-3) - e(-1e-3)) / 2e-3 / -energy.power(h, alpha, g, B, v) - 1))
print("rate of E_alpha against the work, relative difference:", *(f"{e:.1e}" for e in err))
assert max(err) < 1e-8                                       # the differences sum by parts exactly, so this holds on every grid
flat = np.stack([np.ones((4,) * 3), *[np.zeros((4,) * 3)] * 2, np.ones((4,) * 3), np.zeros((4,) * 3), np.ones((4,) * 3)])
B = np.zeros((3, 4, 4, 4)); B[2] = 2.0; v = np.zeros_like(B); v[2] = 0.6; assert abs(energy.energies(1.0, 1.0, flat, B, v)[0] - 64 * 0.5 * 4 / 1.25 * (1 + 0.36 * 1.5625)) < 1e-12

def series(path, loss, work, out=1e-9, bad=0, end=562):
    t = np.arange(0, end + 1, 2.0); w = work * t / 507; e = 1 - loss * t / 507 - w
    with open(path, "w") as f: csv.writer(f).writerows([judge.COLUMNS] + [[a, 7e-6 * (1 - loss * a / 507), 4e-6 * b, 4e-6 * out, 4e-6 * k, bad, 1e-3] for a, b, k in zip(t, e, w)])
def out(*a): r = subprocess.run([sys.executable, os.path.join(H, "judge.py"), *a], capture_output=True, text=True); return r.stdout + r.stderr

with tempfile.TemporaryDirectory() as d:
    a, b = os.path.join(d, "a.csv"), os.path.join(d, "b.csv")
    series(a, 0.16, 0.1); series(b, 0.16 * 0.8 ** 3, 0.1); o = out("fixed", a, b); print(o); assert "order 3.00" in o and "PASSED" in o and "INTERVENTIONS: OURS" in o
    series(a, 0.16, 0.1, out=1.5e-2); o = out("fixed", a, b); assert "FAILED" in o and "INTERVENTIONS: SHARED" in o
    series(a, 0.24, 0); series(b, 0.21, 0); o = out("live", a, b); print(o); assert "FAILED" in o and "LOSS: SHARED" in o
    series(b, 0.24 * 0.6 ** 3, 0); o = out("live", a, b); assert "PASSED" in o and "LOSS: OURS" in o
    series(b, 0.05 * 0.6, 0); series(a, 0.05, 0); assert "LOSS: IN PART" in out("live", a, b)
    series(b, 0.1, 0, end=540); assert "NOT JUDGED" in out("live", a, b)
    h, c, alpha, g, A, v = state(24); s = energy.root(g); B = energy.curl(A, h) / s; P = energy.power(h, alpha, g, B, v); z = np.zeros_like(alpha)   # a state that stands still: the work grows evenly
    for k, t in enumerate((0, 2, 4)): np.savez(os.path.join(d, f"t{k}.npz"), t=t, levels=1, h_0=h, x_0=c, y_0=c, z_0=c, alpha_0=alpha, g_0=g, B_0=B, v_0=v, rho_0=alpha, use_0=z + 1, flag_0=z)
    out("table", d, "2.0", a); r = [list(map(float, x)) for x in list(csv.reader(open(a)))[1:]]
    assert len(r) == 3 and abs(r[2][4] / (4 * P) - 1) < 1e-12 and 0 < r[0][3] < r[0][2] and r[0][5] == 0
print("all as planted")
