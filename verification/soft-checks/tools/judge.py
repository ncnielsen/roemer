#!/usr/bin/env python3
"""Judge the eight soft checks by the marks of ../plan_marks.md (committed before this script was written).

    python3 judge.py --roemer PATH/TO/roemer [--sxs SXS1132_H22.txt] [--headon FINE.h5 COARSE.h5] [--out judgement.json]

Reads the repository's own result files; SXS1132_H22.txt: t, Re h22, Im h22 of SXS:BBH:1132v3.0 Lev4, extrapolated N = 2 (sxs package), for 2c;
FINE.h5, COARSE.h5: the outputs of runs/head_on_d1274_n97.toml and _n77.toml, for check 1. Needs numpy and h5py."""
import argparse, json, os, re, subprocess, sys, tempfile
import h5py, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); V = os.path.join(HERE, "..", ".."); ROOT = os.path.join(V, "..")
MS = 4.925490947e-3
res = {}

def mark(key, what, value, lo, hi, note=""):
    ok = bool(lo <= value <= hi)
    res[key] = {"what": what, "value": float(value), "mark": [float(lo), float(hi)], "inside": ok, "note": note}
    print(f"{key:4s} {'inside ' if ok else 'OUTSIDE'} {what}: {value:.6g} (mark {lo:.6g} .. {hi:.6g}) {note}")
def note(key, what, value):
    res[key] = {"what": what, "reported": value}; print(f"{key:4s} reported {what}: {value}")

def r1():
    f = h5py.File(V + "/orbiting-binary/results/binary_r1f.h5"); M = 1.010
    h = f["horizon_3"]; t = h["t"][:]; s = (t >= 220) & (t <= 250)
    mean = lambda c: np.nanmean(h[c][:][s])
    mark("2a", "M_H/M of the final hole", mean("M_H") / M, 0.95161 - 0.0007, 0.95161 + 0.0007)
    mark("2b", "spin chi", mean("chi"), 0.68643 * 0.99, 0.68643 * 1.01)
    def tmax(name, r=30):
        w = h5py.File(V + f"/orbiting-binary/results/{name}.h5")["waves"]; t = w["t"][:]
        a = np.hypot(w[f"r{r}_l2m2_re"][:], w[f"r{r}_l2m2_im"][:]); k = int(np.nanargmax(a)); q = slice(k - 2, k + 3)
        c = np.polyfit(t[q] - t[k], a[q], 2); return (t[k] - c[1] / (2 * c[0])) / M
    v = tmax("binary_r1f"); mark("3a", "time of the maximum of |r psi4_22| at r = 30 (M)", v, 201.06 - 0.42, 201.06 + 0.42, f"off by {v - 201.06:+.2f} M; the paper's error bar of its limit is 0.2 M")
    note("3a'", "the same, M/32, M/38, BSSN 1.5x", [round(float(tmax(n)), 2) for n in ("binary_r1", "binary_r1m", "binary_r1f_bssn")])
    mark("3b", "J of the final hole", mean("J_akv"), 0.634 * 0.99, 0.634 * 1.01)
def catalogue(sxs):
    out = subprocess.run([sys.executable, ROOT + "/benchmarks/tools/compare_catalogue.py", V + "/orbiting-binary/results/binary_r1f_waves.csv", sxs, "--mass", "1.01"], capture_output=True, text=True, check=True).stdout
    m = float(re.search(r"^Psi4: .*M: ([\d.e+-]+) \(shift", out, re.M).group(1)); mark("2c", "mismatch of psi4_22 with SXS:BBH:1132", m, 0, 1e-3); print(out)
def waves(roemer):
    f = V + "/orbiting-binary/results/binary_r1f.h5"
    for order in (2, 1):
        o = subprocess.run([roemer, "waves", f, "--mass", "1.01", "--order", str(order)], capture_output=True, text=True, check=True).stdout
        x = re.search(r"extrapolated \(order \d\): E_rad = ([\d.e+-]+), J_z,rad = ([\d.e+-]+)", o); print("\n".join(o.splitlines()[1:]))
        mark(f"8a{order}", f"radiated energy at infinity, order {order} (code units)", float(x.group(1)), 0.03506 * 0.98, 0.03506 * 1.02)
        mark(f"8b{order}", f"radiated angular momentum at infinity, order {order}", float(x.group(2)), 0.232 - 0.0063, 0.232 + 0.0063)
def shock():
    ex = subprocess.run([sys.executable, ROOT + "/benchmarks/tools/srhd_riemann_exact.py"], capture_output=True, text=True, check=True).stdout
    g = lambda k: float(re.search(k + r"\s*=\s*([\d.e+-]+)", ex).group(1))
    p, v, rl, rr, vs = g(r"p\*"), g(r"v\*"), g("behind the rarefaction"), g(r"\(behind the shock\)"), g("shock speed")
    d = np.genfromtxt(HERE + "/../results/shock_tube_400.csv", delimiter=",", skip_header=2); x, rho, vel, pr = d.T
    G = 5 / 3; cs = np.sqrt(G * p / (rl * (1 + G / (G - 1) * p / rl))); tail = 0.5 + 0.4 * (v - cs) / (1 - v * cs); front = 0.5 + 0.4 * vs; cd = 0.5 + 0.4 * v
    w = front - tail; m = (x > tail + w / 4) & (x < front - w / 4)
    mark("4a", "shell velocity over the exact one", np.median(vel[m]) / v, 0.999, 1.001, f"{np.median(vel[m]):.5f} against {v:.5f}, {m.sum()} zones")
    mark("4a'", "pressure of the constant state over the exact one", np.median(pr[m]) / p, 0.999, 1.001)
    mark("4b", "largest density of the shell over the exact one", rho[x > tail].max() / rr, 0.95, 1.05)
    lo, hi = rl + 0.1 * (rr - rl), rl + 0.9 * (rr - rl); z = (x > tail) & (x < front - 0.5 * (front - cd)) & (rho > lo) & (rho < hi)
    mark("4c", "zones at the contact (10-90 % of the exact jump)", z.sum(), 0, 14)
    note("4'", "peak velocity over the exact one", round(float(vel.max() / v), 5))
def star():
    log = open(ROOT + "/benchmarks/results/fluid/tov_z4c_h0.25.log").read()
    mark("5a", "largest |rho_c/rho_c(0) - 1| to t = 20, h = 0.25", float(re.search(r"\| = ([\d.e+-]+), max", log).group(1)), 0, 0.0041)
    def series(n): d = np.genfromtxt(ROOT + f"/benchmarks/results/fluid/tov-osc-{n}.txt", delimiter=","); return d[:, 0] * MS, d[:, 1] / d[0, 1] - 1
    def dev(n): t, r = series(n); return float(abs(r[t <= 4.9]).max()), float(abs(r[(t >= 3.5) & (t <= 4.9)].mean()))
    a, b = dev("z4c-h0.375"); mark("5b", "largest deviation to 4.9 ms, h = 0.375", a, 0, 0.030); mark("5c", "secular drift, 3.5-4.9 ms, h = 0.375", b, 0, 0.0077)
    note("5'", "largest deviation and drift: h = 0.5 (Z4c), 0.5 (CCZ4)", [dev("z4c-h0.5"), dev("ccz4-h0.5")])
    note("5''", "with the spacetime fixed, largest deviation to 0.0985 ms / to the end: h = 0.5, 0.375, 0.25", [[round(float(abs(r[t <= 0.0986]).max()), 5), round(float(abs(r).max()), 5)] for t, r in map(series, ("cowling-h0.5", "cowling-h0.375", "cowling-h0.25"))])
def unstable():
    P = json.load(open(HERE + "/../paper_numbers.json")); F, T = (np.array(P[k]["maxima"][:4]) for k in ("font_migration", "thierfelder_migration"))
    d = np.genfromtxt(V + "/unstable-star-collapse/results/migration_h025_box24_fluid.csv", delimiter=",", names=True); n = d.dtype.names; t, r = d[n[0]] * MS, d[n[1]] / d[n[1]][0]
    mx = []
    for i in range(1, len(t) - 1):
        w = abs(t - t[i]) < 0.3
        if t[i] > 0.6 and r[i] == r[w].max(): c = np.polyfit(t[i-1:i+2] - t[i], r[i-1:i+2], 2); mx.append((t[i] - c[1] / (2 * c[0]), r[i] - c[1] ** 2 / (4 * c[0])))
    O = np.array(mx[:4]); dt = [np.diff(a[:, 0]) for a in (F, T, O)]
    for i in range(3): m = (dt[0][i] + dt[1][i]) / 2; mark(f"6a{i+1}", f"interval between maxima {i+1} and {i+2} (ms)", dt[2][i], m - 0.035, m + 0.035)
    for i in range(4): m = (F[i, 1] + T[i, 1]) / 2; mark(f"6b{i+1}", f"height of maximum {i+1}", O[i, 1], m - 0.030, m + 0.030)
    f = h5py.File(V + "/unstable-star-collapse/results/collapse_tests/collapse_vm001_h025_box12.h5"); h, fl = f["horizon"], f["fluid"]
    m, o, th = h["M_irr"][:], h["rest_mass_outside"][:], h["t"][:]; tm, rm = fl["t"][:], fl["rest_mass"][:]
    k = np.isfinite(m) & (o < 0.01 * rm[0]); print("     horizon t, M_irr, rest mass outside:", [(float(a), round(float(b), 5), round(float(c), 6)) for a, b, c in zip(th, m, o) if np.isfinite(b)])
    q = m[k] / 1.4476; w = q[np.argmax(abs(q - 1))]; mark("6c", "M_irr over the star's mass, the output farthest from 1", w, 0.983, 1.017, f"{k.sum()} outputs")
    ta = th[np.isfinite(m)][0]; mark("6d", f"rest-mass change until the horizon (t = {ta:g})", float(abs(rm[tm <= ta] / rm[0] - 1).max()), 0, 5e-4)
def merger():
    d = json.load(open(V + "/neutron-star-merger/results/results.json")); G = ("n64", "n96", "n128"); t = [d[g]["r400"]["u_mrg"] * MS for g in G]; f = [d[g]["r400"]["Momega"] / d["settings"]["M_bin"] / (2 * np.pi) / MS * 1000 for g in G]
    mark("7a", "merger time at N = 128 (ms)", t[2], 7.80 - 0.09, 7.80 + 0.09); note("7a'", "N = 64, 96, 128 (ms)", [round(x, 3) for x in t])
    mark("7b", "frequency at the merger, N = 64 (Hz)", f[0], 1320, 1360); note("7b'", "N = 64, 96, 128 (Hz)", [round(x) for x in f])
    a = [d[g]["r400"]["A_mrg"] / d["settings"]["M_bin"] for g in G]
    for g, x in zip(G, a): mark("7c " + g, "peak R|h22|/M", x, 0.221, 0.236)
    c, e = t[1] - t[0], t[2] - t[1]; mark("7d", "change of the merger time, 96 to 128 over 64 to 96 (between 0 and 1: monotonic and shrinking)", e / c, 0, 1)
def headon(fine, coarse):
    from headon_energy import energy
    a, b = energy(fine), energy(coarse); e = a["E_inf"]; note("1'", "head-on, fine", a); note("1''", "head-on, coarse", b)
    mark("1", "head-on: E_rad over 5.39e-4", e / 5.39e-4, 0.97, 1.03, f"resolution: coarse/fine - 1 = {b['E_inf'] / e - 1:+.2%}")
ap = argparse.ArgumentParser(); ap.add_argument("--roemer"); ap.add_argument("--sxs"); ap.add_argument("--headon", nargs=2); ap.add_argument("--out"); a = ap.parse_args()
if a.headon: headon(*a.headon)
r1()
if a.sxs: catalogue(a.sxs)
shock(); star(); unstable(); merger()
if a.roemer: waves(a.roemer)
if a.out: json.dump(res, open(a.out, "w"), indent=1)
