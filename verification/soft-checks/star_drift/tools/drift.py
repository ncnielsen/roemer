#!/usr/bin/env python3
"""Tables of the star-drift runs (PLAN.md): drift.py FOLDER [--at T,T,...] [--window W] RUN...

From RUN.txt the means of the relative changes over T ± W; from RUN.prof (the x axis, spherical symmetry) the areal and
proper radius where rho = 0.1 rho_c(0), the lapse at r = 12 and near the edge, and the Misner-Sharp mass at r = 12."""
import argparse
import numpy as np

CHI, GT, KHAT, AT, THETA, GAM, ALPHA, BETA, RHO, P = 0, 1, 7, 8, 14, 15, 18, 19, 22, 26


def series(f):
    d = np.loadtxt(f, ndmin=2)
    # a run resumed from a checkpoint repeats rows: the last one counts
    _, i = np.unique(d[::-1, 0], return_index=True)
    return d[::-1][i]


def profiles(f, txt):
    a = dict(x.split("=") for x in open(txt).readline().split() if "=" in x)
    h, half = float(a.get("h", 0.5)), float(a.get("half", 24))
    m = round(half / h) + 1
    d = np.fromfile(f).reshape(-1, 1 + 27 * m)
    return h * np.arange(m), {r[0]: r[1:].reshape(m, 27) for r in d}


def measures(x, u):
    chi, gyy, gxx = u[:, CHI], u[:, GT + 3], u[:, GT]
    R = x * np.sqrt(gyy / chi)
    g = gxx / chi
    dR = np.gradient(R, x, edge_order=2)
    # K_yy: the areal radius's rate along the normal, dR/dn = -R K_yy/gamma_yy
    K = u[:, KHAT] + 2 * u[:, THETA]
    kth = u[:, AT + 3] / gyy + K / 3
    ms = 0.5 * R * (1 - dR**2 / g + (R * kth) ** 2)
    prop = np.concatenate([[0], np.cumsum(0.5 * (np.sqrt(g[1:]) + np.sqrt(g[:-1])) * np.diff(x))])
    lr = np.log(u[:, RHO])
    i = np.argmax(u[:, RHO] < 1.28e-4)
    w = (np.log(1.28e-4) - lr[i - 1]) / (lr[i] - lr[i - 1])
    at = lambda f, r: np.interp(r, x, f)
    xs = x[i - 1] + w * (x[i] - x[i - 1])
    return dict(R10=at(R, xs), prop10=at(prop, xs), x10=xs, a12=at(u[:, ALPHA], 12), aout=at(u[:, ALPHA], x[-1] - 4 * (x[1] - x[0])),
                M12=at(ms, 12), Mout=at(ms, x[-1] - 4 * (x[1] - x[0])), a0=u[0, ALPHA])


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("folder")
    ap.add_argument("runs", nargs="+")
    ap.add_argument("--at", default="100,300,500,700,900")
    ap.add_argument("--window", type=float, default=100)
    a = ap.parse_args()
    print("run        t   | D_alpha% D_rho%  M0%    s_c%   <s>%   Theta_c   H(r<7)   M(r<18) | R10%  prop10%  a(12)%  a(edge)%  a_c/a(12)%  M(12)%  M(edge)%")
    for n in a.runs:
        f = f"{a.folder}/{n}"
        d = series(f + ".txt")
        x, pr = profiles(f + ".prof", f + ".txt")
        t0 = measures(x, pr[0.0])
        for T in map(float, a.at.split(",")):
            if d[-1, 0] < T + a.window - 1.5:
                continue
            s = abs(d[:, 0] - T) <= a.window
            m = lambda c: 100 * (d[s, c].mean() / d[0, c] - 1)
            q = [measures(x, pr[t]) for t in pr if abs(t - T) <= a.window]
            r = lambda k: 100 * (np.mean([v[k] for v in q]) / t0[k] - 1)
            c = 100 * (np.mean([v["a0"] / v["a12"] for v in q]) / (t0["a0"] / t0["a12"]) - 1)
            print(f"{n:10s} {T:4.0f} | {m(2):7.3f} {m(1):7.3f} {m(7):7.3f} {m(6):6.3f} {m(8):6.3f} {d[s,5].mean():9.2e} {d[s,11].mean():8.2e} {d[s,13].mean():8.2e} |"
                  f" {r('R10'):6.3f} {r('prop10'):6.3f} {r('a12'):7.3f} {r('aout'):7.3f} {c:7.3f} {r('M12'):8.3f} {r('Mout'):8.3f}")
