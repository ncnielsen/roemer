#!/usr/bin/env python3
"""Judge the three tests of PLAN.md: both forms side by side, by the marks and the rule written there (section 4), before the runs ended.

    python3 judge.py pair EVOLVED.h5 FROM_METRIC.h5
    python3 judge.py r1   EVOLVED.h5 FROM_METRIC.h5 [--roemer PATH] [--sxs SXS1132_H22.txt]
    python3 judge.py star EVOLVED_H025.h5 EVOLVED_H0375.h5 FROM_METRIC_H025.h5 FROM_METRIC_H0375.h5
    python3 judge.py star-trial EVOLVED.h5 FROM_METRIC.h5
    python3 judge.py noise FOLDER          (FOLDER/evolved, from_metric, evolved_imposed, from_metric_imposed of run_noise.sh)

Needs numpy and h5py. --roemer adds the extrapolated energy, --sxs the mismatch (as ../soft-checks/tools/judge.py)."""
import argparse, os, re, subprocess, sys, tempfile
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); MS = 4.925490947e-3; M = 1.010
NAMES = ("evolved", "from the metric")

def row(what, v, ref=None, tol=None, scatter=None, size=False):
    """One quantity in both forms. ref, tol: the mark ref ± tol (tol None: a reference without a mark). size: a constraint, only the factor counts."""
    e = [abs(x) if size else abs(x - ref) if ref is not None else None for x in v]
    inside = [None if tol is None else bool(abs(x - ref) <= tol) for x in v]
    verdict = "no reference"
    if e[0] is not None:
        a, b = e; far = max(a, b) >= 1.5 * min(a, b) and (size or (scatter is not None and abs(v[0] - v[1]) > scatter))
        verdict = f"favours {NAMES[int(b < a)]}" if far or inside[0] != inside[1] else "does not separate the forms"
    m = "" if tol is None else f" mark {ref:.6g} ± {tol:.2g}: {'/'.join('inside' if i else 'OUTSIDE' for i in inside)};"
    print(f"{what:58s} {v[0]:12.6g} {v[1]:12.6g}  {m} {verdict}")

def op(p):
    import h5py
    return h5py.File(p, "r")
def common(f):
    """The common horizon: the last horizon series (the one without a puncture)."""
    return f[sorted(k for k in f if k.startswith("horizon"))[-1]]
def found(h): t, m = h["t"][:], h["M_H"][:]; k = np.isfinite(m); return (float(t[k][0]) if k.any() else np.nan), k
def rms(f, lo): c = f["constraints"]; t, h = c["t"][:], c["H_rms"][:]; return h[t >= lo]

def pair(a, b):
    F = [op(a), op(b)]; H = [common(f) for f in F]; first = [found(h)[0] for h in H]
    for n, f, x in zip(NAMES, F, first): end = f["track"]["t"][-1]; print(f"A1 {n}: to t = {end:g}, common horizon from {x:g}: {'met' if end >= 60 and np.isfinite(x) else 'MISSED'}")
    if not np.isfinite(first).all(): return
    row("A2 H_rms outside, mean from the common horizon on", [float(rms(f, max(first)).mean()) for f in F], size=True)
    row("A2' the same at the end", [float(rms(f, 0)[-1]) for f in F], size=True)
    for what, c in (("A3 horizon mass M_H at the end", "M_H"), ("A3 spin chi at the end", "chi"), ("A3 J at the end", "J_akv")): row(what, [float(h[c][:][found(h)[1]][-1]) for h in H])

def tmax(f, r=30):
    w = f["waves"]; t = w["t"][:]; a = np.hypot(w[f"r{r}_l2m2_re"][:], w[f"r{r}_l2m2_im"][:]); k = int(np.nanargmax(a)); q = slice(k - 2, k + 3)
    c = np.polyfit(t[q] - t[k], a[q], 2); return float((t[k] - c[1] / (2 * c[0])) / M)
def r1(a, b, roemer, sxs):
    P = [a, b]; F = [op(p) for p in P]; H = [common(f) for f in F]
    def mean(h, c): t = h["t"][:]; s = (t >= 220) & (t <= 250); return float(np.nanmean(h[c][:][s]))
    for n, f in zip(NAMES, F): print(f"{n}: to t = {f['track']['t'][-1]:g}")
    row("R1 M_H/M", [mean(h, "M_H") / M for h in H], 0.95161, 0.0007, 0.0007)
    row("R2 spin", [mean(h, "chi") for h in H], 0.68643, 0.0068643, 0.00007)
    row("R4 time of the maximum of |r psi4_22| at r = 30 (M)", [tmax(f) for f in F], 201.06, 0.42, 0.4)
    row("R5 J of the final hole", [mean(h, "J_akv") for h in H], 0.634, 0.00634, 0.001)
    row("R7 H_rms, mean over t >= 220", [float(rms(f, 220).mean()) for f in F], size=True)
    row("R7 H_rms at the end", [float(rms(f, 0)[-1]) for f in F], size=True)
    row("R8 common horizon from", [found(h)[0] for h in H])
    if not roemer: return
    mism, E = [], {1: [], 2: []}
    for p in P:
        with tempfile.TemporaryDirectory() as d:
            for order in (1, 2):
                csv = os.path.join(d, "w.csv")
                o = subprocess.run([roemer, "waves", p, "--mass", "1.01", "--order", str(order), "--out", csv], capture_output=True, text=True, check=True).stdout
                E[order].append(float(re.search(r"extrapolated \(order \d\): E_rad = ([\d.e+-]+)", o).group(1)))
                if sxs and order == 1:
                    c = subprocess.run([sys.executable, HERE + "/../../benchmarks/tools/compare_catalogue.py", csv, sxs, "--mass", "1.01"], capture_output=True, text=True, check=True).stdout
                    mism.append(float(re.search(r"^Psi4: .*M: ([\d.e+-]+) \(shift", c, re.M).group(1)))
    if mism: row("R3 mismatch of psi4_22 with SXS:BBH:1132", mism, 0.0, 1e-3, 1e-4)
    for order in (1, 2): row(f"R6 radiated energy at infinity, order {order} (reported only)", E[order])

def star(files, trial=False):
    def dev(p, end): f = op(p)["fluid"]; t, r = f["t"][:], f["rho_c"][:] / f["rho_c"][0] - 1; u = t * MS; assert t[-1] >= end, f"{p} ends at {t[-1]}"; return t, u, r
    if trial: fine = coarse = files
    else: fine, coarse = [files[0], files[2]], [files[1], files[3]]
    a = [(lambda t, u, r: float(abs(r[t <= 20]).max()))(*dev(p, 20)) for p in fine]
    X = [dev(p, 994.8) for p in coarse]
    b = [float(abs(r[u <= 4.9]).max()) for _, u, r in X]; c = [float(abs(r[(u >= 3.5) & (u <= 4.9)].mean())) for _, u, r in X]
    for what, v, m in (("5a largest |rho_c/rho_c(0) - 1| to t = 20", a, 0.0041), ("5b the same to 4.9 ms", b, 0.030), ("5c |mean deviation| over 3.5 to 4.9 ms", c, 0.0077)):
        row(what, v, 0.0, None if trial else m, size=True)

def noise(folder):
    for s in ("", "_imposed"):
        print(f"== algebraic constraints {'imposed' if s else 'not imposed'}")
        out = [subprocess.run([sys.executable, HERE + "/../ten-checks/scripts/judge.py", os.path.join(folder, n + s)], capture_output=True, text=True).stdout.splitlines() for n in ("evolved", "from_metric")]
        for x, y in zip(*[[l for l in o if l[:2] in ("1a", "1b", "1c", "1d") and "z4c" in l] for o in out]):
            print(f"{x}\n{'':5s}{'from the metric':58s} {y[64:]}")
        worst = 0.0
        for name in sorted(os.listdir(os.path.join(folder, "evolved" + s))):
            if not name.endswith(".csv"): continue
            x, y = [np.array([[float(v) for v in l.split(",")] for l in open(os.path.join(folder, n + s, name)) if l[:1].isdigit()]) for n in ("evolved", "from_metric")]
            k = min(len(x), len(y)); d = float(np.nanmax(abs(x[:k, 4] / y[:k, 4] - 1)[x[:k, 4] > 0])); worst = max(worst, d); print(f"     {name}: largest relative difference of the error {d:.2e}")
        print(f"     prediction (the forms agree to 1 %): {'met' if worst <= 0.01 else 'MISSED'}")

if __name__ == "__main__":
    p = argparse.ArgumentParser(); p.add_argument("test", choices=["pair", "r1", "star", "star-trial", "noise"]); p.add_argument("files", nargs="+"); p.add_argument("--roemer"); p.add_argument("--sxs"); a = p.parse_args()
    if a.test != "noise": print(f"{'':58s} {'evolved':>12s} {'from metric':>12s}")
    if a.test == "pair": pair(*a.files)
    elif a.test == "r1": r1(*a.files, a.roemer, a.sxs)
    elif a.test == "noise": noise(*a.files)
    else: star(a.files, a.test == "star-trial")
