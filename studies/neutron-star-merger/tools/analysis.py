import os, sys, json; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import *
from scipy.optimize import brentq
W0 = 0.75 * OMEGA_INIT; TMAX = 3500.0
MS = 1e3 * TSUN                     # ms per Msun
res = {"settings": {"w0": W0, "w0_over_omega_init": 0.75, "tmax": TMAX, "M_ADM": MADM, "M_bin": MBIN}}
wave = {}
for run in RUNS:
    d = {}
    for r in RADII:
        t, h = strain_r(run, r, W0, TMAX); R, rs = rstar(r); u = t - rs
        um, am = peak(u, np.abs(h), 1000, 2200)
        ph = phase(h); om = CubicSpline(u, ph).derivative()(um)
        tp, p4 = psi4(load(run), r); k = tp <= TMAX
        up, ap = peak(tp[k] - rs, np.abs(p4[k]), um - 150, um + 150)
        d[f"r{int(r)}"] = dict(u_mrg=um, A_mrg=R * am, Momega=om * MBIN, u_psi4peak_local=up)
        if r == 400.0: wave[run] = dict(u=u, h=R * h, ph=ph)
    u, A, P = extrapolate(run, W0, TMAX, order=1)
    um, am = peak(u, A, 1000, 2200); om = CubicSpline(u, P).derivative()(um)
    d["extrap1"] = dict(u_mrg=um, A_mrg=am, Momega=om * MBIN)
    wave[run]["ext"] = (u, A, P)
    # systematics: spread over cut-off (0.5,0.75,1.0 w_init), record end (full, 3500, 3000), radius 300/400, extrapolation
    vals = []
    for fac in [0.5, 0.75, 1.0]:
        for tm in [None, 3500.0, 3000.0]:
            for r in [300.0, 400.0]:
                t, h = strain_r(run, r, fac * OMEGA_INIT, tm); R, rs = rstar(r)
                um_, _ = peak(t - rs, np.abs(h), 1000, 2200)
                om_ = CubicSpline(t - rs, phase(h)).derivative()(um_)
                vals.append((um_, om_ * MBIN))
    vals = np.array(vals)
    d["sys"] = dict(u_min=vals[:, 0].min(), u_max=vals[:, 0].max(), Mw_min=vals[:, 1].min(), Mw_max=vals[:, 1].max())
    # cycles to merger from u = 100 (after the junk) at r=400
    w = wave[run]; ph = CubicSpline(w["u"], w["ph"])
    u400 = d["r400"]["u_mrg"]
    d["gw_cycles_u100_to_mrg"] = (ph(u400) - ph(100.0)) / (2 * np.pi)
    d["gw_cycles_u0_to_mrg"] = (ph(u400) - ph(0.0)) / (2 * np.pi)
    # orbits from the tracks to coordinate time t = u_mrg
    f = load(run); tr = f["track"]; tt = tr["t"][:]
    ang = np.unwrap(np.arctan2(tr["y2"][:] - tr["y1"][:], tr["x2"][:] - tr["x1"][:]))
    sep = np.hypot(tr["x2"][:] - tr["x1"][:], tr["y2"][:] - tr["y1"][:])
    k = tt <= u400
    d["orbits_track_to_t=u_mrg"] = (ang[k][-1] - ang[0]) / (2 * np.pi)
    d["sep_coord_at_t=u_mrg"] = float(sep[k][-1])
    # rest mass, constraints
    fl = f["fluid"]; tf = fl["t"][:]; m = fl["rest_mass"][:]
    k = tf <= u400
    d["rest_mass_0"] = m[0]; d["dM_rel_at_mrg"] = (np.interp(u400, tf, m) - m[0]) / m[0]
    d["dM_rel_maxabs_to_mrg"] = np.max(np.abs(m[k] - m[0])) / m[0]
    d["dM_rel_end"] = (m[-1] - m[0]) / m[0]; d["t_end"] = float(tf[-1])
    c = f["constraints"]; tc = c["t"][:]
    d["H_rms_0"] = c["H_rms"][0]; d["M_rms_0"] = c["M_rms"][0]
    d["H_rms_mrg"] = np.interp(u400, tc, c["H_rms"][:]); d["M_rms_mrg"] = np.interp(u400, tc, c["M_rms"][:])
    k = tc <= u400
    d["H_rms_max_to_mrg"] = c["H_rms"][k].max()
    res[run] = d

# convergence of merger time
def ratio(p):
    a, b, c = (1 / 64) ** p, (1 / 96) ** p, (1 / 128) ** p
    return (a - b) / (b - c)
conv = {}
for key in ["r400", "extrap1"]:
    t = [res[r][key]["u_mrg"] for r in RUNS]
    R = (t[0] - t[1]) / (t[1] - t[2])
    conv[key] = dict(t=t, ratio=R, monotonic=bool((t[0] - t[1]) * (t[1] - t[2]) > 0))
    if conv[key]["monotonic"] and R > 1.0:
        p = brentq(lambda p: ratio(p) - R, 0.01, 20); conv[key]["order"] = p
    f = [res[r][key]["Momega"] for r in RUNS]
    conv[key]["Momega"] = f; conv[key]["Momega_ratio"] = (f[0] - f[1]) / (f[1] - f[2])
res["conv_tmrg"] = conv
res["Q_ratio"] = {p: ratio(p) for p in [1, 2, 3, 4]}
res["Q_cook"] = {p: ((1/64)**p - (1/96)**p) / ((1/64)**p - (1/128)**p) for p in [1, 2, 3, 4]}

# phase differences (no alignment), r = 400 and extrapolated, on a common u grid
def ph_on(run, u, ext=False):
    w = wave[run]
    if ext: uu, A, P = w["ext"]; return CubicSpline(uu, P)(u)
    return CubicSpline(w["u"], w["ph"])(u)
umin = 50.0; umrg_first = min(res[r]["r400"]["u_mrg"] for r in RUNS)
ug = np.arange(umin, 2400, 2.0)
dph = {}
for ext in [False, True]:
    lab = "ext" if ext else "r400"
    p = {r: ph_on(r, ug, ext) for r in RUNS}
    # remove 2pi ambiguities: branch from early-time agreement
    for r in RUNS:
        p[r] -= 2 * np.pi * np.round(np.median((p[r] - p["n128"])[(ug > 100) & (ug < 400)]) / (2 * np.pi))
    d1 = p["n64"] - p["n96"]; d2 = p["n96"] - p["n128"]; d3 = p["n64"] - p["n128"]
    dph[lab] = dict(u=ug, d64_96=d1, d96_128=d2, d64_128=d3)
    out = {}
    for uu in [500, 1000, 1200, 1400, 1500, umrg_first]:
        i = np.argmin(abs(ug - uu))
        out[f"{uu:.0f}"] = dict(d64_96=d1[i], d96_128=d2[i], d64_128=d3[i], ratio=d1[i] / d2[i] if d2[i] != 0 else None)
    res["dphi_" + lab] = out
res["u_mrg_first"] = umrg_first
np.savez(D + "dphi.npz", **{f"{k}_{kk}": v for k, dd in dph.items() for kk, v in dd.items()})
import pickle; pickle.dump(wave, open(D + "wave.pkl", "wb"))
json.dump(res, open(D + "results.json", "w"), indent=1, default=float)
print(json.dumps(res, indent=1, default=lambda x: round(float(x), 6)))
