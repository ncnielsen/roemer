"""Judges the runs of PLAN.md, section 9: judge4.py k3_half.h5 k3_one.h5
Written on 30 December 2026 at 00:25, before the numbers of either run were read. The horizon is read on level 7, beside it on 8 and 6. J is J_akv, as in judge3.py."""
import sys
import h5py, numpy as np
from judge3 import horizon

M_TOOLKIT, J_TOOLKIT = 0.88720, 0.83919


def fall(m):
    return 1 - m / np.maximum.accumulate(m)


def judge(half, one):
    out = []
    say = lambda k, ok, text: out.append((k, bool(ok), text))
    t1, m1, _ = horizon(one, "level7")
    t, m, j = horizon(half, "level7")
    for x in (t, t1):
        assert abs(x[0]) < 1e-9 and abs(x[-1] - 101.376) < 1e-6 and len(x) == 34, (x[0], x[-1], len(x))
    f1 = float(fall(m1)[-1])
    say("control", abs(f1 - 0.034) <= 0.001, f"with kappa_3 = 1 M_irr has fallen by {f1:.3%} at the end (3.4 % to within 0.1 %)")
    f = fall(m)
    most = float("inf") if np.isnan(f).any() else float(f.max())
    say("a", most <= 1e-3, f"with kappa_3 = 0.5 M_irr falls by at most {most:.4%} (0.1 %)")
    k = int(np.argmin(abs(t - 98.304)))
    em, ej = m[k] / M_TOOLKIT - 1, j[k] / J_TOOLKIT - 1
    say("b", abs(em) <= 1e-3 and abs(ej) <= 2e-3, f"at t = {t[k]:.3f} M_irr {m[k]:.5f}, {em:+.4%} from the Toolkit (0.1 %); J {j[k]:.5f}, {ej:+.4%} (0.2 %)")
    return out


if __name__ == "__main__":
    half, one = (h5py.File(p, "r") for p in sys.argv[1:3])
    r = judge(half, one)
    for k, ok, text in r:
        print(f"{k}: {'met' if ok else 'MISSED'}: {text}")
    print("PASSED" if all(ok for _, ok, _ in r) else "nothing concluded" if not r[0][1] else "NOT PASSED")
    print("\n t        M_irr 0.5  1        J 0.5    1        H_rms 0.5  1   (level 7)")
    (t, a, ja), (_, b, jb) = horizon(half, "level7"), horizon(one, "level7")
    ca, cb = half["constraints"]["H_rms"][:], one["constraints"]["H_rms"][:]
    for i in range(0, len(t), 3):
        print(f"{t[i]:8.3f} {a[i]:.5f} {b[i]:.5f}  {ja[i]:.5f} {jb[i]:.5f}  {ca[i]:.3e} {cb[i]:.3e}")
    for lev in ("level8", "level6"):
        print(lev, "largest fall:", *(f"{float(np.nanmax(fall(horizon(f, lev)[1]))):.4%}" for f in (half, one)))
