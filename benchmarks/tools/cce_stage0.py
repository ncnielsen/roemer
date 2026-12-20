"""Stage 0 of the CCE gate (plan_cce_gate.md, section 6): the stopping rule applied as written to re-extractions
with a later start. For each start time and radius: G4 (the ratio of Δh20 over the criterion's window to the
reference's, provisional window as in cce_gate.py) and the mean |h22| over the last 10 M of the record against the
reference's mean |h22| over the same times after its peak. A start time passes if both hold at both radii:
G4 in [0.8, 1.2] and the level at most twice the reference's.
usage: cce_stage0.py SXS_NPZ_DIR T:R:FILE.h5 [T:R:FILE.h5 ...]   (T = start time, R = worldtube radius)"""
import os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cce_gate as cg

def main():
    cg.SXS = sys.argv[1]
    rt, ref = cg.load_sxs("Lev5_rhOverM_BondiCce_R0292.h5"); pref = cg.peak(rt, ref[(2, 2)])
    runs = {}
    for a in sys.argv[2:]:
        t, r, f = a.split(":", 2)
        runs.setdefault(float(t), {})[float(r)] = f
    for t0 in sorted(runs):
        files = runs[t0]; data = {r: cg.load_ours(f) for r, f in files.items()}
        pk = {r: cg.peak(u, md[(2, 2)]) for r, (u, md) in data.items()}
        T = min(80.0, float(np.floor(min(u[-1] - pk[r][0] - 5 for r, (u, md) in data.items()))))
        ok_all = len(files) == 2
        for r in sorted(files):
            u, md = data[r]; p = pk[r][0]
            def dh(t, x, pp):
                hi = (t - pp >= T - 10) & (t - pp <= T) if T < 80 else (t - pp >= 70) & (t - pp <= 80)
                lo = (t - pp >= -50) & (t - pp <= -40)
                return np.mean(x[hi].real) - np.mean(x[lo].real)
            g4 = dh(u, md[(2, 0)], p) / dh(rt, ref[(2, 0)], pref[0])
            e = u[-1] - p
            last = (u - p >= e - 10)
            lvl = np.mean(np.abs(md[(2, 2)][last]))
            sr = (rt - pref[0] >= e - 10) & (rt - pref[0] <= e)
            lref = np.mean(np.abs(ref[(2, 2)][sr]))
            ok = 0.8 <= g4 <= 1.2 and lvl <= 2 * lref
            ok_all &= ok
            print(f"t_start {t0:g}, r = {r:g}: peak u {p:.2f} M, record to +{e:.1f} M, window [-50, {T:.0f}]; "
                  f"G4 ratio {g4:.3f}; late |h22| {lvl:.4f} vs reference {lref:.4f} (ratio {lvl / lref:.2f}) -> {'pass' if ok else 'fail'}")
        print(f"t_start {t0:g}: {'PASSES' if ok_all else 'fails'} the stage 0 rule" + ("" if len(files) == 2 else " (only one radius completed)"))

if __name__ == "__main__":
    main()
