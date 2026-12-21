"""The CCE gate under option (B) (plan_cce_gate.md sections 6, 7, 13): G1 on strains rebuilt from each side's news by
fixed-frequency integration (omega_0 = 0.067) and on the (2,2) news aligned at its own peak; G2 on the rebuilt strains;
G3 on the rebuilt strain's ringdown (judged if both records reach +45 M); G4 on the raw h20 (as cce_gate.py).
usage: cce_gate_b.py SXS_NPZ_DIR CCE_R30.h5 CCE_R50.h5"""
import os, sys, json
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cce_gate as cg

W0 = 0.067

def ffi(t, n, w0=W0):
    om = 2 * np.pi * np.fft.fftfreq(len(t), t[1] - t[0])
    return np.fft.ifft(np.fft.fft(n) / (1j * np.where(np.abs(om) < w0, np.sign(om + 1e-30) * w0, om)))

def main():
    cg.SXS = sys.argv[1]
    rt, ref = cg.load_sxs("Lev5_rhOverM_BondiCce_R0292.h5")
    tg = np.arange(rt[-1] - 1500, rt[-1], 0.1)
    href = cg.interp(tg, rt, ref[(2, 2)]); nref = np.gradient(href, tg); hrb = ffi(tg, nref)
    pr_h, pr_n = cg.peak(tg, hrb), cg.peak(tg, nref)
    ours = {}
    for r, f in [(30, sys.argv[2]), (50, sys.argv[3])]:
        u, N = cg.load_ours(f, "news"); n = N[(2, 2)] * cg.M
        uh, H = cg.load_ours(f, "strain")
        ours[r] = dict(u=u, n=n, h=ffi(u, n), h20=H[(2, 0)], uh=uh)
        ours[r]["ph"] = cg.peak(u, ours[r]["h"]); ours[r]["pn"] = cg.peak(u, n)
    T = float(np.floor(min(min(o["u"][-1] - o["ph"][0], o["u"][-1] - o["pn"][0]) - 5 for o in ours.values())))
    full = T >= 80.0
    T = min(T, 80.0)
    g = np.arange(-50, T + 1e-9, 0.1)
    res = {"window": [-50, T], "provisional": not full}
    G1 = {}
    for r, o in ours.items():
        mh = cg.mismatch(g, cg.interp(g + o["ph"][0], o["u"], o["h"]), tg - pr_h[0], hrb)
        mn = cg.mismatch(g, cg.interp(g + o["pn"][0], o["u"], o["n"]), tg - pr_n[0], nref)
        G1[str(r)] = {"rebuilt_strain": mh[0], "shift_h": mh[1], "news": mn[0], "shift_n": mn[1]}
    worst = max(max(v["rebuilt_strain"], v["news"]) for v in G1.values())
    G1["verdict"] = "pass" if worst <= 1.0e-2 else ("fail" if worst > 2.3e-2 else "undecided")
    res["G1"] = G1
    o30, o50 = ours[30], ours[50]
    m12 = cg.mismatch(g, cg.interp(g + o30["ph"][0], o30["u"], o30["h"]), o50["u"] - o50["ph"][0], o50["h"])[0]
    n12 = cg.mismatch(g, cg.interp(g + o30["pn"][0], o30["u"], o30["n"]), o50["u"] - o50["pn"][0], o50["n"])[0]
    res["G2"] = {"rebuilt_strain_r30_r50": m12, "news_r30_r50": n12,
                 "verdict": "pass" if (m12 < min(G1["30"]["rebuilt_strain"], G1["50"]["rebuilt_strain"]) or m12 <= 1.8e-3) else "fail"}
    judged = all(o["u"][-1] - o["ph"][0] >= 45 for o in ours.values())
    wr, gr = cg.ringdown(tg - pr_h[0], hrb, 10, 40)
    G3 = {"ref": {"omega": wr, "gamma": gr}}
    ok = True
    for r, o in ours.items():
        hi = min(40.0, o["u"][-1] - o["ph"][0] - 2)
        w, gm = cg.ringdown(o["u"] - o["ph"][0], o["h"], 10, hi)
        G3[str(r)] = {"omega": w, "gamma": gm, "d_omega": w / wr - 1, "d_gamma": gm / gr - 1, "fit_to": hi}
        ok &= abs(w / wr - 1) <= 0.02 and abs(gm / gr - 1) <= 0.10
    G3["verdict"] = ("pass" if ok else "fail") if judged else "reported only (record shorter than +45 M)" + (": would pass" if ok else ": would fail")
    res["G3"] = G3
    # G4 on raw h20, the same definition as cce_gate.py (window of the raw strain peak)
    G4 = {}
    pref = cg.peak(rt, ref[(2, 2)])
    okg = True
    for r, f in [(30, sys.argv[2]), (50, sys.argv[3])]:
        u, md = cg.load_ours(f)
        p = cg.peak(u, md[(2, 2)])[0]
        Tr = min(80.0, float(np.floor(min(cg.load_ours(x)[0][-1] - cg.peak(*[cg.load_ours(x)[0], cg.load_ours(x)[1][(2, 2)]])[0] for x in sys.argv[2:4]) - 5)))
        def dh(t, x, pp):
            hi = (t - pp >= Tr - 10) & (t - pp <= Tr) if Tr < 80 else (t - pp >= 70) & (t - pp <= 80)
            lo = (t - pp >= -50) & (t - pp <= -40)
            return np.mean(x[hi].real) - np.mean(x[lo].real)
        ratio = dh(u, md[(2, 0)], p) / dh(rt, ref[(2, 0)], pref[0])
        G4[str(r)] = ratio; okg &= 0.8 <= ratio <= 1.2
    G4["verdict"] = "pass" if okg else "fail"
    res["G4"] = G4
    print(json.dumps(res, indent=1, default=float))

if __name__ == "__main__":
    main()
