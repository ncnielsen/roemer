"""The CCE gate of plan_cce_gate.md (committed f9f1deb, 20 Dec 2026 22:34), applied as written.
usage: cce_gate.py SXS_NPZ_DIR CCE_R30.h5 CCE_R50.h5 OUT_DIR [WAVES_CSV]
SXS_NPZ_DIR: the reference files converted by sxs_to_npz.py (one process per file). Units: ours in M = M1 + M2 = 1.010."""
import sys, json, numpy as np, h5py
M = 1.010
DT = 0.1
W = (-50.0, 80.0)

SXS = "."

def load_sxs(name):
    z = np.load(f"{SXS}/{name.replace('.h5', '.npz')}")
    return z["t"], {(l, m): z[f"l{l}m{m}"] for l in range(2, 5) for m in range(-l, l + 1)}

def load_ours(path, series="strain"):
    with h5py.File(path) as h:
        g = h[series]; u = g["u"][:] / M
        modes = {(l, m): (g[f"l{l}m{m}_re"][:] + 1j * g[f"l{l}m{m}_im"][:]) / M for l in range(2, 5) for m in range(-l, l + 1)}
    return u, modes

def peak(t, x, half=4.0):
    a = np.abs(x); k = np.argmax(a); s = np.abs(t - t[k]) <= half
    c = np.polyfit(t[s] - t[k], a[s], 2); dt = -c[1] / (2 * c[0])
    return t[k] + dt, np.polyval(c, dt)

def interp(tq, t, x):
    return np.interp(tq, t, x.real) + 1j * np.interp(tq, t, x.imag)

def mismatch(g, a, tb, b, shifts=np.arange(-5, 5.0001, 0.025)):
    """a on grid g (relative to its peak), b(tb) relative to its peak. No conjugation."""
    best = (1.0, 0.0, 0.0); na = np.sqrt(np.sum(abs(a) ** 2))
    for s in shifts:
        bb = interp(g + s, tb, b)
        ov = np.sum(a * np.conj(bb))
        m = 1 - abs(ov) / (na * np.sqrt(np.sum(abs(bb) ** 2)))
        if m < best[0]: best = (m, s, np.angle(ov))
    return best

def ringdown(t, x, lo, hi):
    s = (t >= lo) & (t <= hi)
    return abs(np.polyfit(t[s], np.unwrap(np.angle(x[s])), 1)[0]), -np.polyfit(t[s], np.log(np.abs(x[s])), 1)[0]

# Berti, Cardoso & Will 2006 Table II, l = m = 2, n = 0: j, M omega_R, M omega_I
BCW = np.array([[0.0, .3737, .0890], [0.1, .3870, .0887], [0.2, .4021, .0883], [0.3, .4195, .0877], [0.4, .4398, .0869],
                [0.5, .4641, .0856], [0.6, .4940, .0838], [0.7, .5326, .0808], [0.8, .5860, .0756], [0.9, .6716, .0649]])
def remnant(w, g):
    from scipy.interpolate import CubicSpline
    j = np.linspace(0, 0.9, 9001)
    wr, wi = CubicSpline(BCW[:, 0], BCW[:, 1])(j), CubicSpline(BCW[:, 0], BCW[:, 2])(j)
    k = np.argmin(abs(wr / wi - w / g))
    return wr[k] / w, j[k]

def main():
    global SXS
    SXS, F30, F50, OUT = sys.argv[1:5]
    WAVES = sys.argv[5] if len(sys.argv) > 5 else None
    ref_t, ref = load_sxs("Lev5_rhOverM_BondiCce_R0292.h5")
    ours = {30: load_ours(F30), 50: load_ours(F50)}
    res = {"criterion": "plan_cce_gate.md at f9f1deb", "M": M}
    pk = {r: peak(u, md[(2, 2)]) for r, (u, md) in ours.items()}
    pref = peak(ref_t, ref[(2, 2)])
    res["peak"] = {str(r): {"u": pk[r][0], "amp": pk[r][1], "record_end_after_peak": ours[r][0][-1] - pk[r][0]} for r in ours}
    res["peak"]["ref"] = {"u": pref[0], "amp": pref[1]}
    full = all(ours[r][0][-1] - pk[r][0] >= W[1] + 5 for r in ours)
    T = W[1] if full else float(np.floor(min(ours[r][0][-1] - pk[r][0] - 5 for r in ours)))
    res["window"] = [W[0], T]; res["provisional"] = not full
    g = np.arange(W[0], T + 1e-9, DT)
    def on(r, key=(2, 2)):
        u, md = ours[r]; return interp(g + pk[r][0], u, md[key])
    # G1
    G1 = {}
    for r in ours:
        m, s, ph = mismatch(g, on(r), ref_t - pref[0], ref[(2, 2)])
        G1[str(r)] = {"mismatch": m, "shift": s, "phase": ph}
    ms = [G1[k]["mismatch"] for k in G1]
    G1["verdict"] = "pass" if max(ms) <= 1.0e-2 else ("fail" if max(ms) > 2.3e-2 else "undecided")
    res["G1"] = G1
    # G2
    u50, md50 = ours[50]
    m12, s12, _ = mismatch(g, on(30), u50 - pk[50][0], md50[(2, 2)])
    G2 = {"mismatch_r30_r50": m12, "shift": s12}
    G2["verdict"] = "pass" if (m12 < min(ms) or m12 <= 1.8e-3) else "fail"
    res["G2"] = G2
    # G3
    G3 = {}
    need = 45.0
    judged = all(ours[r][0][-1] - pk[r][0] >= need for r in ours)
    wref, gref = ringdown(ref_t - pref[0], ref[(2, 2)], 10, 40)
    G3["ref"] = {"omega": wref, "gamma": gref, "M_f": remnant(wref, gref)[0], "chi_f": remnant(wref, gref)[1]}
    ok = True
    for r in ours:
        u, md = ours[r]
        w_, g_ = ringdown(u - pk[r][0], md[(2, 2)], 10, 40)
        mf, ch = remnant(w_, g_)
        G3[str(r)] = {"omega": w_, "gamma": g_, "d_omega": w_ / wref - 1, "d_gamma": g_ / gref - 1, "M_f": mf, "chi_f": ch}
        ok &= abs(w_ / wref - 1) <= 0.02 and abs(g_ / gref - 1) <= 0.10
    G3["verdict"] = ("pass" if ok else "fail") if judged else ("reported only (record shorter than +45 M)" + (": would pass" if ok else ": would fail"))
    res["G3"] = G3
    # G4
    def dh20(t, x, p, T):
        hi = (t - p >= T - 10) & (t - p <= T) if T < W[1] else (t - p >= 70) & (t - p <= 80)
        lo = (t - p >= -50) & (t - p <= -40)
        return np.mean(x[hi].real) - np.mean(x[lo].real)
    dref = dh20(ref_t, ref[(2, 0)], pref[0], T)
    G4 = {"ref": dref}
    ok = True
    for r in ours:
        u, md = ours[r]; d = dh20(u, md[(2, 0)], pk[r][0], T)
        G4[str(r)] = {"dh20": d, "ratio": d / dref}; ok &= 0.8 <= d / dref <= 1.2
    G4["verdict"] = "pass" if ok else "fail"
    res["G4"] = G4
    # reported, not judged
    rep = {}
    for r in ours:
        rr = {}
        for key in [(3, 3), (4, 4), (2, 1)]:
            a = on(r, key)
            if np.sum(abs(a) ** 2) > 0:
                m, s, ph = mismatch(g, a, ref_t - pref[0], ref[key])
                rr[f"h{key[0]}{key[1]}"] = m
        # news and psi4 (2,2): reference news/psi4 by differentiating its strain
        for ser, nd in [("news", 1), ("psi4", 2)]:
            u, md = load_ours(F30 if r == 30 else F50, ser)
            x = md[(2, 2)] * M ** nd  # units: news ~ h/M -> M dh/du: our columns /M already; times M^nd for M-scaled
            y = ref[(2, 2)]
            for _ in range(nd): y = np.gradient(y, ref_t)
            if ser == "psi4": y = -y
            pp = peak(u, x); py = peak(ref_t, y)
            gg = np.arange(W[0], T + 1e-9, DT)
            m, s, ph = mismatch(gg, interp(gg + pp[0], u, x), ref_t - py[0], y)
            rr[ser + "22"] = m
        rr["peak_ratio_h22"] = pk[r][1] / pref[1]
        if r == 30 and not full:
            T30 = float(np.floor(ours[30][0][-1] - pk[30][0] - 5)); g30 = np.arange(W[0], T30 + 1e-9, DT)
            rr["G1_own_window"] = {"window": [W[0], T30], "mismatch": mismatch(g30, interp(g30 + pk[30][0], *[ours[30][0], ours[30][1][(2, 2)]]), ref_t - pref[0], ref[(2, 2)])[0]}
        rep[str(r)] = rr
    for name in ["Lev5_rhOverM_BondiCce_R0513.h5", "Lev4_rhOverM_BondiCce_R0292.h5", "Lev5_rhOverM_Extrapolated_N3_CoM_Mem.h5"]:
        t, md = load_sxs(name); p = peak(t, md[(2, 2)])
        rep[name] = {str(r): mismatch(g, on(r), t - p[0], md[(2, 2)])[0] for r in ours}
    if WAVES:
        import csv
        rows = list(csv.reader(open(WAVES))); head = rows[0]; d = np.array(rows[1:], dtype=float)
        uw = d[:, head.index("u")] / M; hw = -(d[:, head.index("rh_l2m2_re")] + 1j * d[:, head.index("rh_l2m2_im")]) / M  # roemer waves strain is -h
        pw = peak(uw, hw); Tw = min(T, uw[-1] - pw[0] - 1); gw = np.arange(W[0], Tw + 1e-9, DT)
        rep["waves_extrapolated_vs_cce"] = {"window": [W[0], Tw], **{str(r): mismatch(gw, interp(gw + pk[r][0], ours[r][0], ours[r][1][(2, 2)]), uw - pw[0], hw)[0] for r in ours},
                                            "waves_vs_ref": mismatch(gw, interp(gw + pw[0], uw, hw), ref_t - pref[0], ref[(2, 2)])[0]}
    res["reported"] = rep
    json.dump(res, open(f"{OUT}/cce_gate_result.json", "w"), indent=1, default=float)
    print(json.dumps(res, indent=1, default=float))
    # plot
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(3, 1, figsize=(8, 9), sharex=True)
    gp = np.arange(-120, ref_t[-1] - pref[0], DT)
    gp = gp[gp <= 90]
    ax[0].plot(gp, np.abs(interp(gp + pref[0], ref_t, ref[(2, 2)])), "k", lw=2, label="SXS:BBH_ExtCCE:0001 (Lev5, R = 292)")
    cols = {30: "C0", 50: "C3"}
    for r in ours:
        u, md = ours[r]; s = G1[str(r)]["shift"]; ph = G1[str(r)]["phase"]
        tt = u - pk[r][0]
        ax[0].plot(tt - s, np.abs(md[(2, 2)]), cols[r], label=f"Roemer CCE, worldtube r = {r}")
        ax[1].plot(tt - s, (md[(2, 2)] * np.exp(-1j * ph)).real, cols[r])
        ax[2].plot(tt - s, md[(2, 0)].real - np.mean(md[(2, 0)].real[(tt >= -50) & (tt <= -40)]), cols[r])
    ax[1].plot(gp, interp(gp + pref[0], ref_t, ref[(2, 2)]).real, "k", lw=1)
    lo = (ref_t - pref[0] >= -50) & (ref_t - pref[0] <= -40)
    ax[2].plot(gp, np.interp(gp + pref[0], ref_t, ref[(2, 0)].real) - np.mean(ref[(2, 0)].real[lo]), "k", lw=2)
    for a in ax:
        a.axvspan(W[0], T, color="0.92", zorder=0)
    ax[0].set_ylabel("|r h22| / M"); ax[1].set_ylabel("Re r h22 / M (aligned)"); ax[2].set_ylabel("Re r h20 / M − mean[−50,−40]")
    ax[2].set_xlabel("u − u_peak (M)"); ax[0].legend(fontsize=8); ax[0].set_xlim(-120, 90)
    ax[0].set_title(f"CCE gate: window [{W[0]:.0f}, {T:.0f}] M {'(provisional)' if not full else ''}")
    fig.tight_layout(); fig.savefig(f"{OUT}/cce_vs_extcce0001.png", dpi=110)


if __name__ == "__main__":
    main()
