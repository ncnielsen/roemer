"""The verdicts of ../PLAN.md, section 8.

    judge.py table FOLDER RS OUT.csv            from the fields of a run (one file t*.npz a time, see `table`) the series below
    judge.py fixed FIXED_025.csv FIXED_020.csv  the second star (row 26): loss less work, field outside, interventions
    judge.py live  LIVE_025.csv LIVE_015.csv    the first star (row 9): the loss of E_mag
Series: t,E_mag,E_alpha,E_alpha_outside,work,interventions,rho_c. Criteria, window and means are those of the failed rows, unchanged."""
import csv, glob, math, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import energy

T, HALF, ORDER, OUTSIDE = 507.0, 0.25 / 4.92549e-3, 1.5, 1e-4
OURS = {"fixed": (0.1713, 0.0844), "live": (0.242, 0.215)}       # results/magnetised_star: PLAN_blind.md and README.md
COLUMNS = ["t", "E_mag", "E_alpha", "E_alpha_outside", "work", "interventions", "rho_c"]


def table(folder, rs, out):
    """Each t*.npz: t, levels (a number); for level i: h_i, x_i, y_i, z_i (1D), alpha_i, g_i[6], B_i[3], v_i[3], rho_i, use_i (1: not covered by a finer
    level), flag_i (cells where the recovery failed). The work is summed on one level only (the fixed spacetime): by the trapezium rule in time."""
    rows, last, work = [], None, 0.0
    for t, f in sorted((float(np.load(f)["t"]), f) for f in glob.glob(os.path.join(folder, "t*.npz"))):
        q = np.load(f); n = int(q["levels"]); o = np.zeros(3); bad, rho_c, P = 0, 0.0, float("nan")
        for i in range(n):
            h, a, g, B, v, use = float(q[f"h_{i}"]), q[f"alpha_{i}"], q[f"g_{i}"], q[f"B_{i}"], q[f"v_{i}"], q[f"use_{i}"]
            e, d = energy.energies(h, a, g, B, v, use); x, y, z = np.meshgrid(q[f"x_{i}"], q[f"y_{i}"], q[f"z_{i}"], indexing="ij")
            o += [e, d.sum(), d[x * x + y * y + z * z > rs * rs].sum()]; bad += int((q[f"flag_{i}"] * use != 0).sum()); rho_c = max(rho_c, float((q[f"rho_{i}"] * use).max()))
            if n == 1: P = energy.power(h, a, g, B, v)
        if last: work += 0.5 * (t - last[0]) * (P + last[1])
        last = (t, P); rows.append([t, *o, work if n == 1 else float("nan"), bad, rho_c])
    with open(out, "w") as w: csv.writer(w).writerows([COLUMNS] + rows)


def mean(t, y, name):
    if t[-1] < T + HALF: sys.exit(f"NOT JUDGED: {name} ends at t = {t[-1]}, before the window's end {T + HALF:.1f}")
    if not np.isfinite(y).all(): sys.exit(f"NOT JUDGED: {name} holds a value that is not finite")
    return float(y[abs(t - T) <= HALF].mean())


def judge(kind, files):
    hs = (0.25, 0.20) if kind == "fixed" else (0.25, 0.15); m, clean = [], True
    for f, h in zip(files, hs):
        r = list(csv.DictReader(open(f))); s = {k: np.array([float(x[k]) for x in r]) for k in COLUMNS}
        if kind == "live": y = 1 - s["E_mag"] / s["E_mag"][0]
        else:
            e = s["E_alpha"][0]; y = 1 - s["E_alpha"] / e - s["work"] / e
            out, bad = float((s["E_alpha_outside"] / e).max()), int(s["interventions"].sum()); clean &= out < OUTSIDE and bad == 0
            print(f"h = {h}: outside the star at most {out:.1e} (criterion < {OUTSIDE:g}), interventions {bad} (criterion 0)")
        m.append(mean(s["t"], y, f))
    p = math.log(m[0] / m[1]) / math.log(hs[0] / hs[1]) if min(m) > 0 else float("nan"); met = p >= ORDER
    print(f"{'loss less work' if kind == 'fixed' else 'loss of E_mag'}: {m[0]:.4f} (h = {hs[0]}), {m[1]:.4f} (h = {hs[1]}), order {p:.2f} (criterion at least {ORDER}); Roemer {OURS[kind]}")
    print(f"THE CHECK: {'PASSED' if met and clean else 'FAILED'}")
    if kind == "fixed": print(f"THE FIELD OUTSIDE AND THE INTERVENTIONS: {'OURS' if clean else 'SHARED'}")
    else:
        like = all(0.5 <= a / b <= 2 for a, b in zip(m, OURS[kind])); print(f"THE LOSS: {'OURS' if met else 'SHARED' if like else 'IN PART'}")


if __name__ == "__main__":
    if len(sys.argv) == 5 and sys.argv[1] == "table": table(sys.argv[2], float(sys.argv[3]), sys.argv[4])
    elif len(sys.argv) == 4 and sys.argv[1] in ("fixed", "live"): judge(sys.argv[1], sys.argv[2:])
    else: sys.exit(__doc__)
