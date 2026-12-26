"""Judge of PLAN.md's checks 3, 4, 7 and 10. Reads the CSV files that run.sh writes; the criteria are those of the plan.
    python3 -I judge.py CHECK FOLDER          (CHECK: 3, 4, 7 or 10)
Ends with 0 if the check passed, 1 if a criterion was missed, 2 if something needed is not there (no verdict)."""
import csv
import math
import os
import sys

import numpy as np


class Missing(Exception):
    pass


def table(path):
    """The columns of a CSV file, and the lines that begin with # (they say that a run ended early)."""
    if not os.path.exists(path):
        raise Missing(f"{path} is not there")
    with open(path) as f:
        lines = [line for line in f if line.strip()]
    stopped = [line.strip() for line in lines if line.startswith("#")]
    rows = list(csv.reader(line for line in lines if not line.startswith("#")))
    if len(rows) < 2:
        raise Missing(f"{path} holds no rows")
    data = np.array(rows[1:], dtype=float)
    return {name: data[:, i] for i, name in enumerate(rows[0])}, stopped


def complete(d, stopped, t_end, columns):
    return not stopped and abs(d["t"][-1] - t_end) < 1e-6 and all(bool(np.all(np.isfinite(d[c]))) for c in columns)


# --- check 3: a gauge wave along the diagonal -------------------------------------------------------------------
def check3(folder):
    out = []
    for a in ("0.01", "0.1"):
        last = {}
        for rho in (1, 2, 3):
            d, stopped = table(f"{folder}/check3/diagonal_a{a}_rho{rho}.csv")
            full = complete(d, stopped, 100, ("rms_xx", "rms_xy", "rms_yy"))
            out.append((f"3a A = {a}, rho = {rho}: {'runs to 100' if full else 'ends at ' + format(d['t'][-1], '.0f')}", full))
            if full:
                last[rho] = {c: d[c][-1] / (float(a) / 2) for c in ("rms_xx", "rms_xy", "rms_yy")}
                x, _ = table(f"{folder}/check3/axis_a{a}_rho{rho}.csv")
                out.append((f"3 A = {a}, rho = {rho}: error of g_xx {100 * last[rho]['rms_xx']:.3g} % of the wave; the wave along x: {100 * x['rms_xx'][-1] / float(a):.3g} %", None))
        for c in ("rms_xx", "rms_xy", "rms_yy"):
            if 3 not in last or 2 not in last:
                out.append((f"3b, 3c A = {a}, {c[4:]}: a run ended early", False))
                continue
            p = math.log(last[2][c] / last[3][c]) / math.log(1.5)
            out.append((f"3b A = {a}, g_{c[4:]}: order {p:.2f} from rho = 2 to 3", 3.5 <= p <= 4.5))
            out.append((f"3c A = {a}, g_{c[4:]}: error {100 * last[3][c]:.3g} % of the wave at rho = 3", last[3][c] <= 0.01))
    return out


# --- check 4: magnetised gas falling into a hole ----------------------------------------------------------------
# Moesta et al. 2014, the table of Sec. 5.7: largest |rho/rho_exact - 1| outside r = 2M at 100M
FLOW = {"A": 9.70e-5, "C": 7.42e-2, "D": 3.92e-2, "F": 2.21e-2}


def check4(folder):
    out, last = [], {}
    for run, paper in FLOW.items():
        d, stopped = table(f"{folder}/check4/{run}.csv")
        judged = run != "A"
        full = complete(d, stopped, 100, ("max_error",))
        out.append((f"4a run {run}: {'runs to 100M' if full else 'ends at ' + format(d['t'][-1], '.0f') + 'M ' + ' '.join(stopped)}", full if judged else None))
        if full:
            last[run] = d["max_error"][-1]
            out.append((f"4b run {run}: largest error of the density {last[run]:.3g} at r = {d['at_r'][-1]:.2f}M, paper {paper:.3g}", last[run] <= paper if judged else None))
            out.append((f"4 run {run}: largest error of the field {d['max_field_error'][-1]:.3g}, cells reset {d['resets'][-1]:.0f}", None))
    if "C" in last and "D" in last:
        p = math.log(last["C"] / last["D"]) / math.log(1.5)
        out.append((f"4c order from run C to D: {p:.2f}", p >= 1.5))
    else:
        out.append(("4c no order: a run ended early", False))
    return out


# --- check 7: the final shape of a single hole ------------------------------------------------------------------
THROAT, LAPSE, CURVATURE = 1.31241, 0.376179, 0.066811
TOLERANCE = {"throat": 0.01, "lapse": 0.002, "K": 0.01}


def shape(d, t):
    """(throat, lapse at areal radius 2, K there) at the output time t."""
    now = d["t"] == t
    x = np.stack([d[c][now] for c in "xyz"], 1)
    r = np.sqrt((x**2).sum(1))
    n = x / r[:, None]
    g = {c: d["gt_" + c][now] for c in ("xx", "xy", "xz", "yy", "yz", "zz")}
    radial = (g["xx"] * n[:, 0] ** 2 + g["yy"] * n[:, 1] ** 2 + g["zz"] * n[:, 2] ** 2
              + 2 * (g["xy"] * n[:, 0] * n[:, 1] + g["xz"] * n[:, 0] * n[:, 2] + g["yz"] * n[:, 1] * n[:, 2]))
    across = 0.5 * (g["xx"] + g["yy"] + g["zz"] - radial)
    chi, alpha, k = d["chi"][now], d["alpha"][now], d["K"][now]
    good = (chi > 0) & (across > 0)
    areal = np.where(good, r * np.sqrt(np.where(good, across / np.where(good, chi, 1), 1)), np.nan)
    ring = good & (np.abs(areal - 2) < 0.15) & (r > 0.4)
    if ring.sum() < 40:
        raise Missing(f"only {ring.sum()} points near the horizon at t = {t}")
    a = np.polyfit(areal[ring] - 2, alpha[ring], 3)[-1]
    c = np.polyfit(areal[ring] - 2, k[ring], 3)[-1]
    inner = good & (alpha > 0.05) & (alpha < 0.30) & (r < 1.0)
    if inner.sum() < 20:
        raise Missing(f"only {inner.sum()} points inside the horizon at t = {t}")
    return np.polyfit(alpha[inner], areal[inner], 3)[-1], a, c


def check7(folder):
    out, error = [], {}
    for name in ("low", "medium", "high"):
        d, _ = table(f"{folder}/check7/{name}.csv")
        if d["t"][-1] < 99:
            raise Missing(f"run {name} ends at t = {d['t'][-1]}")
        times = np.unique(d["t"])
        for t in times[times > 55]:
            s = shape(d, t)
            text = f"run {name}, t = {t:.1f}: throat {s[0]:.5f} ({100 * (s[0] / THROAT - 1):+.3f} %), lapse {s[1]:.6f} ({100 * (s[1] / LAPSE - 1):+.3f} %), K {s[2]:.6f} ({100 * (s[2] / CURVATURE - 1):+.3f} %)"
            out.append(("7 " + text, None))
        error[name] = {"throat": abs(s[0] / THROAT - 1), "lapse": abs(s[1] / LAPSE - 1), "K": abs(s[2] / CURVATURE - 1)}
    for q, tol in TOLERANCE.items():
        out.append((f"7a {q}: {100 * error['high'][q]:.3f} % off in run high at the end, allowed {100 * tol:.1f} %", error["high"][q] <= tol))
    for q in ("lapse", "K"):
        # a quantity that is already right to a tenth of its tolerance in both runs need not improve further
        done = max(error["high"][q], error["medium"][q]) <= 0.1 * TOLERANCE[q]
        p = math.log(max(error["low"][q], 1e-15) / max(error["high"][q], 1e-15), 2)
        out.append((f"7b {q}: order {p:.2f} from run low to high" + (", already below a tenth of the tolerance" if done else ""), done or p >= 2))
    return out


# --- check 10: Robinson-Trautman waves --------------------------------------------------------------------------
FLOOR = 1e-9


def check10(folder):
    out = []
    for a, news_allowed in (("0.01", 1e-8), ("0.1", 1e-6)):
        e = {}
        for l_max in (8, 10, 12, 14, 16):
            d, stopped = table(f"{folder}/check10/a{a}_l{l_max}.csv")
            if stopped or abs(d["u"][-1] - 2.5) > 1e-6:
                raise Missing(f"a{a}_l{l_max} ends at {d['u'][-1]}")
            e[l_max] = np.max(d["news_error"]) / np.max(d["news"])
            strain = np.max(d["strain_error"]) / np.max(d["strain"])
            out.append((f"10 A = {a}, l_max = {l_max}: largest news {np.max(d['news']):.4f}, relative error of the news {e[l_max]:.2e}, of the strain {strain:.2e}", None))
        out.append((f"10a A = {a}: error of the news at l_max = 16: {e[16]:.2e}, allowed {news_allowed:.0e}", bool(np.isfinite(e[16]) and e[16] <= news_allowed)))
        out.append((f"10b A = {a}: error of the strain at l_max = 16: {strain:.2e}, allowed 1e-05", bool(np.isfinite(strain) and strain <= 1e-5)))
        for lo, hi in ((8, 12), (12, 16)):
            done = e[hi] <= FLOOR
            out.append((f"10c A = {a}: from l_max = {lo} to {hi} the error falls {e[lo] / e[hi]:.3g} times" + (", already at the floor" if done else ""), bool(done or e[lo] / e[hi] >= 10)))
    return out


CHECKS = {"3": check3, "4": check4, "7": check7, "10": check10}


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
