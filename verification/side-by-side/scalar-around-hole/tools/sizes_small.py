"""The smaller sizes for ../SCALAR_LISTS.md: sizes_small.py > ../results/spin06/sizes_small.txt     (numpy, scipy; under a minute)
Roemer's points next to the cut-out, the outer edge, the other program's reading, and how much of each run's difference is the hole's own change."""
import csv, os, sys
import numpy as np
from numpy.polynomial.legendre import leggauss
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sizes import C, WC, Field, ks_r, switch

HERE = os.path.dirname(os.path.abspath(__file__)); U, WU = leggauss(400)


def average(a):
    """the exact average for M = 1 by the second way of exact_spin06.py, with fixed nodes"""
    b = np.sqrt(1 - a * a); rp, rm = 1 + b, 1 - b; s = (U + 1) / 2; r = rp + (s / (1 - s)) ** 2; J = 2 * s / (1 - s) ** 3
    S = (48 * np.real((r[:, None] - 1j * a * C) ** -6.0) * (r[:, None] ** 2 + a * a * C**2)) @ WC / 2; return (WU / 2 * J * S * np.log((r - rm) / (r - rp)) / (rp - rm)).sum()


print("exact averages:", ", ".join(f"spin {a}: {average(a):.8f}" for a in (0.0, 0.5, 0.6)))
print("\nRoemer's points next to the cut-out (sphere 1.05M, three evolved points wanted on both sides along every axis)")
for a, zone in ((0.6, (1.3, 1.7)), (0.5, (1.3, 1.7))):
    for h in (0.1, 1 / 15, 0.05):
        i = np.arange(-40, 41); X = np.stack(np.meshgrid(i, i, i, indexing="ij")); act = ((X * h) ** 2).sum(0) >= 1.05**2 - 1e-12; full = act.copy()
        for ax in range(3):
            for o in (1, 2, 3, -1, -2, -3): full &= np.roll(act, o, ax)
        cop = act & ~full; r = ks_r(a, X.reshape(3, -1) * h + 1e-12).reshape(act.shape); rp = 1 + np.sqrt(1 - a * a); inz = (r > zone[0]) & (r < zone[1])
        print(f"  spin {a}, h = {h:.4f}: {cop.sum()} points with copied rates, out to r = {r[cop].max():.3f} (horizon {rp:.3f}, {(rp - r[cop].max())/h:.1f} spacings outside them); {(cop & inz).sum()} of them in the zone, largest switch factor there {switch(r[cop], zone).max():.3f}; points of the zone along the x axis {inz[40:, 40, 40].sum()}; zone's end to the horizon {(rp - zone[1])/h:.2f} spacings")
f = Field(0.6, None); R = 102.4; c = 0.3; e = 1e-2; rf = lambda r: r * f.at(np.array([r]), c)[0]
print(f"\nouter edge at {R}M: d(r phi)/dr of the exact field {(rf(R + e) - rf(R - e))/2/e:.3e}, so a settled field would be raised by {-(rf(R + e) - rf(R - e))/2/e/f.modes[0][0]*100:+.4f} % of the average; a front starting at the hole is back from the edge after about {2*R:.0f}M, later than 160M")
print("\nthe other program's reading, on the exact start slices (quasi-isotropic radius, horizon at r_+/4), cell-centred points, 4-point interpolation, 48 even angles in the upper half, 64 around")
rp = f.rp; BL = lambda q: q * (1 + rp / 4 / q) ** 2
for h in (0.05, 1 / 30):
    T, F = np.meshgrid((np.arange(48) + 0.5) * np.pi / 96, np.arange(64) * np.pi / 32, indexing="ij"); T, F = T.ravel(), F.ravel(); x = rp / 4 * np.stack([np.sin(T) * np.cos(F), np.sin(T) * np.sin(F), np.cos(T)])
    s = x / h - 0.5; i0 = np.floor(s); t = s - i0; L = np.stack([-t * (t - 1) * (t - 2) / 6, (t + 1) * (t - 1) * (t - 2) / 2, -(t + 1) * t * (t - 2) / 2, (t + 1) * t * (t - 1) / 6]); p = 0
    for i in range(4):
        for j in range(4):
            for k in range(4): y = (i0 + np.array([[i - 1], [j - 1], [k - 1]]) + 0.5) * h; q = np.sqrt((y * y).sum(0)); p = p + L[i, 0] * L[j, 1] * L[k, 2] * f.at(BL(q), y[2] / q)
    w = np.sin(T); e0 = f.at(0 * T + rp, np.cos(T)); print(f"  h = {h:.4f}: interpolation and angles {100*((w*p).sum()/w.sum()/f.modes[0][0]-1):+.4f} %, angles alone {100*((w*e0).sum()/w.sum()/f.modes[0][0]-1):+.4f} %")
print("\nthe hole's own change in Roemer's runs (from the area and the angular momentum measured), and what is left of the difference")
for n, a in (("roemer_a06_h010", 0.6), ("roemer_a06_h0067", 0.6), ("roemer_a05_h010", 0.5)):
    d = list(csv.DictReader(open(f"{HERE}/../results/spin06/{n}.csv"))); ex = average(a)
    for t in (100, 160) if a == 0.6 else (100,):
        q = min(d, key=lambda z: abs(float(z["t"]) - t)); A, J, p = (float(q[k]) for k in ("area", "angular_momentum", "phi")); M = np.sqrt(A / 16 / np.pi + 4 * np.pi * J * J / A); own = average(J / M**2) / M**2
        print(f"  {n} at {float(q['t']):.1f}M: M {100*(M-1):+.3f} %, J {100*(J/a-1):+.3f} %: the exact average of that hole {100*(own/ex-1):+.3f} %; the run {100*(1e3*p/ex-1):+.3f} %; left {100*(1e3*p/own-1):+.3f} %")
    print("     by time, % from the planned exact value: " + ", ".join(f"{t}M {100*(1e3*float(min(d, key=lambda z: abs(float(z['t'])-t))['phi'])/ex-1):+.3f}" for t in (10, 20, 30, 40, 60, 80, 100, 120, 140, 160) if t <= float(d[-1]["t"])))
print("\nthe same for the other program (its table holds the area only, so twice: with the angular momentum kept, and with the spin a/M kept)")
for n in ("a06_coarse", "a06_fine"):
    d = list(csv.DictReader(open(f"{HERE}/../results/spin06/{n}.csv"))); ex = average(0.6); A0 = 8 * np.pi * 1.8
    for t in (100, 160):
        q = min(d, key=lambda z: abs(float(z["t"]) - t)); A, p = float(q["area"]), float(q["phi"]); M = np.sqrt(A / 16 / np.pi + 4 * np.pi * 0.36 / A); o1 = average(0.6 / M**2) / M**2; o2 = ex * A0 / A
        print(f"  {n} at {float(q['t']):.1f}M: area {100*(A/A0-1):+.3f} %; the exact average of that hole {100*(o1/ex-1):+.3f} or {100*(o2/ex-1):+.3f} %; the run {100*(p/ex-1):+.3f} %; left {100*(p/o1-1):+.3f} or {100*(p/o2-1):+.3f} %")
