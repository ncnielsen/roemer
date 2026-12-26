"""Judge of PLAN.md's checks 1, 2, 8 and 9. Reads the CSV files that run.sh writes; the criteria are those of the plan.
    python3 -I judge.py CHECK FOLDER          (CHECK: 1, 2, 8 or 9)
Ends with 0 if the check passed, 1 if a criterion was missed, 2 if something needed is not there (no verdict)."""
import csv
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


class Missing(Exception):
    pass


def table(path):
    """The columns of a CSV file; a line that begins with # ends the run early and is kept as 'stopped'."""
    if not os.path.exists(path):
        raise Missing(f"{path} is not there")
    lines = [line for line in open(path) if line.strip()]
    stopped = [line.strip() for line in lines if line.startswith("#")]
    rows = list(csv.reader(line for line in lines if not line.startswith("#")))
    if len(rows) < 2:
        raise Missing(f"{path} holds no rows")
    if rows[0][0] == "law":
        return {row[0]: [float(v) for v in row[1:]] for row in rows[1:]}, stopped
    data = np.array(rows[1:], dtype=float)
    return {name: data[:, i] for i, name in enumerate(rows[0])}, stopped


# --- check 1: the ringing ---------------------------------------------------------------------------------------
OMEGA, GAMMA = 0.3737, 0.0890
WINDOW = (20.0, 50.0)
TOL_OMEGA, TOL_GAMMA = 0.02, 0.07


def residual(t, y, w, g):
    e = np.exp(-g * (t - t[0]))
    a = np.stack([e * np.cos(w * t), e * np.sin(w * t)], 1)
    c = np.linalg.lstsq(a, y, rcond=None)[0]
    return float(np.sum((y - a @ c) ** 2))


def fit(t, y):
    """One damped wave by least squares: a coarse search over omega and gamma, then smaller and smaller steps."""
    _, w, g = min((residual(t, y, w, g), w, g) for w in np.linspace(0.2, 0.6, 41) for g in np.linspace(0.02, 0.2, 37))
    dw, dg = 0.01, 0.005
    for _ in range(60):
        _, a, b = min((residual(t, y, w + i * dw, g + j * dg), w + i * dw, g + j * dg) for i in (-1, 0, 1) for j in (-1, 0, 1))
        if (a, b) == (w, g):
            dw, dg = dw / 2, dg / 2
        w, g = a, b
    return w, g


def ringing(t, y, radius):
    late = t >= radius
    peak = t[late][np.argmax(np.abs(y[late]))]
    inside = (t >= peak + WINDOW[0] - 1e-9) & (t <= peak + WINDOW[1] + 1e-9)
    if t[-1] < peak + WINDOW[1] - 0.5:
        raise Missing(f"r = {radius}: the record ends {t[-1] - peak:.1f}M after the peak, {WINDOW[1]}M are needed")
    return peak, *fit(t[inside], y[inside])


def check1(folder):
    d, _ = table(f"{folder}/check1/waves.csv")
    out = []
    for radius in (10, 15, 20, 25, 30):
        peak, w, g = ringing(d["t"], d[f"r{radius}_l2m0_re"], radius)
        ok = abs(w / OMEGA - 1) <= TOL_OMEGA and abs(g / GAMMA - 1) <= TOL_GAMMA
        text = f"r = {radius}: peak {peak:.2f}, frequency {w:.4f} ({100 * (w / OMEGA - 1):+.2f} %), damping {g:.4f} ({100 * (g / GAMMA - 1):+.2f} %)"
        out.append((f"1 {text}", ok if radius >= 20 else None))
    return out


# --- check 2: four matter laws ----------------------------------------------------------------------------------
# Read et al. 2009, Table III: greatest mass of the table and % of the fit, radius at 1.4 and % of the fit
READ = {"mpa1": (2.461, -0.16, 12.473, -0.26), "h4": (2.032, -0.85, 13.774, 1.34), "eng": (2.240, -0.05, 12.059, -0.69), "ms1": (2.767, -0.54, 14.918, 0.06)}
TOL_LAW = 0.002


def check2(folder):
    d, _ = table(f"{folder}/check2/laws.csv")
    out = []
    for law, (m, mp, r, rp) in READ.items():
        if law not in d:
            raise Missing(f"no row for {law}")
        for what, ours, paper in (("greatest mass", d[law][0], m * (1 + mp / 100)), ("radius at 1.4", d[law][3], r * (1 + rp / 100))):
            e = ours / paper - 1
            out.append((f"2 {law}, {what}: {ours:.4f}, paper {paper:.4f} ({100 * e:+.3f} %)", abs(e) <= TOL_LAW))
    return out


# --- check 8: the gauge wave ------------------------------------------------------------------------------------
AMPLITUDES, RHOS = ("0.01", "0.1"), (1, 2, 4)
ORDER = (3.5, 4.5)
IN_STEP = 0.3                # an error above this part of the amplitude says that the wave is out of step: no order from it


def check8(folder):
    with open(f"{HERE}/reference/babiuc_fig7.csv") as f:
        paper = {(r["amplitude"], int(r["rho"]), int(r["t"])): float(r["linf_gxx"]) for r in csv.DictReader(f)}
    out = []
    for a in AMPLITUDES:
        last = {}
        for rho in RHOS:
            d, stopped = table(f"{folder}/check8/a{a}_rho{rho}.csv")
            full = not stopped and abs(d["t"][-1] - 1000) < 1e-6 and bool(np.all(np.isfinite(d["linf_gxx"])))
            out.append((f"8a A = {a}, rho = {rho}: {'runs to 1000' if full else 'ends at ' + format(d['t'][-1], '.0f')}", full))
            if not full:
                continue
            at = {int(round(t)): e for t, e in zip(d["t"], d["linf_gxx"])}
            ratio = [(at[t] / paper[a, rho, t], t) for t in range(100, 1001, 10)]
            worst, t = max(ratio)
            out.append((f"8b A = {a}, rho = {rho}: largest error over the paper's, from T = 100 on: {worst:.3g} (at {t})", worst <= 1))
            last[rho] = at[1000]
        for lo, hi in ((1, 2), (2, 4)):
            if lo not in last or hi not in last:
                out.append((f"8c A = {a}, rho = {lo} to {hi}: no order, a run ended early", False))
            elif last[lo] > IN_STEP * float(a):
                out.append((f"8c A = {a}, rho = {lo} to {hi}: out of step at rho = {lo} (error {last[lo]:.3g})", None if lo == 1 else False))
            else:
                p = math.log2(last[lo] / last[hi])
                out.append((f"8c A = {a}, rho = {lo} to {hi}: order {p:.2f} at T = 1000", ORDER[0] <= p <= ORDER[1]))
    return out


# --- check 9: the scalar of a spinning hole ---------------------------------------------------------------------
LAMBDA = 0.001
EXACT = {0.0: 1.83333333, 0.5: 1.76653519}      # reference/horizon_average.py
SETTLING = {40: 1.3743, 60: -0.0224, 80: 0.0966}     # reference/settling_1d.txt, spin 0, per cent
TOL_PHI = 0.003


def phi_at(d, t):
    if d["t"][-1] < t - 1.0:
        raise Missing(f"the run ends at t = {d['t'][-1]:.1f}, {t} is needed")
    if t >= 100:
        return float(d["phi"][np.argmin(np.abs(d["t"] - t))])
    i = int(np.clip(np.searchsorted(d["t"], t), 2, len(d["t"]) - 2))
    x, y = d["t"][i - 2:i + 2] - t, d["phi"][i - 2:i + 2]
    return float(np.polyval(np.polyfit(x, y, 3), 0.0))


def check9(folder):
    out = []
    for name, spin in (("a05_h010", 0.5), ("a05_h0067", 0.5), ("a00_h010", 0.0)):
        d, _ = table(f"{folder}/check9/{name}.csv")
        if d["t"][-1] >= 99 and not np.all(d["found"][np.abs(d["t"] - 100) < 1] > 0):
            raise Missing(f"{name}: no horizon at 100M")
        e = phi_at(d, 100) / (LAMBDA * EXACT[spin]) - 1
        out.append((f"9a {name}: average at 100M {phi_at(d, 100):.7f}, exact {LAMBDA * EXACT[spin]:.7f} ({100 * e:+.2f} %)", abs(e) <= TOL_PHI))
        if spin == 0:
            for t, s in SETTLING.items():
                e = phi_at(d, t) / (LAMBDA * EXACT[0.0]) - 1 - s / 100
                out.append((f"9b {name}: at {t}M {100 * e:+.2f} % of the final value from the exact curve", abs(e) <= TOL_PHI))
    return out


CHECKS = {"1": check1, "2": check2, "8": check8, "9": check9}


def main(argv):
    if len(argv) != 2 or argv[0] not in CHECKS:
        print(__doc__)
        return 2
    try:
        lines = CHECKS[argv[0]](argv[1])
    except (Missing, KeyError) as e:
        print(f"check {argv[0]}: no verdict: {e}")
        return 2
    lines = [(text, None if ok is None else bool(ok)) for text, ok in lines]      # numpy's False is not Python's False
    for text, ok in lines:
        print(f"{'reported' if ok is None else 'met     ' if ok else 'MISSED  '} {text}")
    passed = all(ok is not False for _, ok in lines)
    print(f"check {argv[0]}: {'passed' if passed else 'failed'}")
    return 0 if passed else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
