"""All cases of PLAN.md. python3 run.py WHAT FILE; WHAT: main, points, inner, time, flat. One line of numbers per case, as JSON."""
import json
import sys
import time
from model import *

NEUTRAL = 1e-5


def leading(c, count=6):
    w, V = c.modes()
    flat = np.abs(w) < NEUTRAL
    out = dict(neutral=[[z.real, z.imag] for z in w[flat]], modes=[])
    for k in [k for k in np.where(~flat)[0] if w[k].imag >= -1e-12][:count]:
        m = c.measures(V[:, k])
        out["modes"].append(dict(rate=w[k].real, freq=w[k].imag, kappa=m["kappa"], peak=m["peak"], half=m["half"]))
    out["neutral_kappa"] = [c.measures(V[:, k])["kappa"] for k in np.where(flat)[0]]
    return out


def main(what, path):
    f = open(path, "a")

    def put(**k):
        f.write(json.dumps(k, default=float) + "\n"); f.flush()
    cases = [(e_, d, R) for R in (32.0, 48.0) for e_ in ("E1", "E2", "E3") for d in ("D1", "D2", "D2rho", "D3")]
    for e_, d, R in cases if what not in ("flat", "distance", "strength") else []:
        t = time.time()
        if what == "main":
            for N in (64, 96):
                put(edge=e_, damping=d, R=R, method="spectral", N=N, inner=1.5, **leading(Case(Cheb(N, 1.5, R), e_, d)))
        if what == "inner":
            put(edge=e_, damping=d, R=R, method="spectral", N=64, inner=1.8, **leading(Case(Cheb(64, 1.8, R), e_, d)))
        if what == "points":
            # first order: the planned dissipation 0.1 leaves waves of the grid's own scale unstable inside the hole (kept for D1 at 32M); 0.5 does not
            runs = [(e_, 200, 4, 0.1)] if e_ == "E1" else [(e_, 80, 4, 0.5)]
            if e_ == "E1" and d != "D2rho":
                runs += [("E1f", 80, 4, 0.5), ("E1f", 110, 4, 0.5), ("E1f", 110, 6, 0.5)]
            if d == "D1" and R == 32:
                runs += [("E1f", 80, 4, 0.1)] if e_ == "E1" else [(e_, 80, 4, 0.1)]
            for g, N, order, sigma in runs:
                put(edge=g, damping=d, R=R, method=f"order {order}", N=N, sigma=sigma, inner=1.5, **leading(Case(Points(N, 1.5, R, order, sigma), g, d)))
        if what == "time":
            c = Case(Cheb(64, 1.5, R), e_, d)
            y, P = c.start(), expm(10 * c.L)
            rows = []
            for k in range(1001):
                if k <= 100 or k % 50 == 0:
                    m = c.measures(y); rows.append([10 * k, m["metric"], m["constraint"]])
                y = P @ y
            put(edge=e_, damping=d, R=R, rows=rows)
        print(e_, d, R, round(time.time() - t, 1), flush=True)
    if what == "distance":                                     # not in the plan: see RESULTS.md
        for e_, R, a in [("E2", 11.8, 1.8)] + [(g, x, 1.5) for g in ("E1", "E2") for x in (11.8, 16.0, 21.8, 28.8, 64.0, 96.0)]:
            put(edge=e_, damping="D1", R=R, method="spectral", N=72, inner=a, **leading(Case(Cheb(72, a, R), e_, "D1")))
    if what == "strength":                                     # not in the plan: constant gamma_0 of other strengths
        for g0 in (0.3, 0.5, 2.0, 4.0):
            DAMPING["c"] = (lambda r: g0 + 0 * r, lambda r: 1 + 0 * r, 0.0)
            for g in ("E1", "E3"):
                put(edge=g, damping=g0, R=32.0, method="spectral", N=64, inner=1.5, **leading(Case(Cheb(64, 1.5, 32.0), g, "c")))
    if what == "flat":
        DAMPING["none"] = (lambda r: 0 * r, lambda r: 0 * r, 0.0)
        w, _ = Case(Cheb(32, 1.0, 2.0), "E1", "none", M=0.0, both_ends=True).modes()
        worst = max(np.abs(w - 1j * k * np.pi).min() for k in range(1, 6))
        print(f"K5 flat space between held spheres at 1 and 2, frequencies k pi, k = 1..5: largest error {worst:.1e} (allowed 1e-6)", "met" if worst < 1e-6 else "MISSED")


main(sys.argv[1], sys.argv[2])
