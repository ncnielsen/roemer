"""Judges the runs of PLAN.md, section 10: judge5.py k3_fine.h5 k3_long.h5
Written on 30 December 2026, before the runs were started. The horizon is read on level 7."""
import sys
import h5py, numpy as np
from judge3 import horizon
from judge4 import fall


def largest(x):
    return float("inf") if np.isnan(x).any() else float(np.max(x))


def judge(fine, long):
    out = []
    say = lambda k, ok, text: out.append((k, bool(ok), text))
    t, m, j = horizon(fine, "level7")
    assert abs(t[0]) < 1e-9 and abs(t[-1] - 101.376) < 1e-6 and len(t) == 34, (t[-1], len(t))
    k = int(np.argmin(abs(t - 98.304)))
    f, em, ej = largest(fall(m)), m[k] / 0.887467 - 1, j[k] / 0.84 - 1
    say("c", f <= 1.8e-4 and abs(em) <= 5e-4 and abs(ej) <= 1e-3, f"fine: M_irr falls by at most {f:.4%} (0.018 %); at t = {t[k]:.3f} it is {m[k]:.6f}, {em:+.4%} from Z4c (0.05 %), J {j[k]:.5f}, {ej:+.4%} (0.1 %)")
    t, m, j = horizon(long, "level7")
    assert abs(t[0]) < 1e-9 and abs(t[-1] - 399.36) < 1e-6 and len(t) == 131, (t[-1], len(t))
    f, ej = largest(fall(m)), largest(abs(j[t >= 25] / 0.84 - 1))
    say("d", f <= 3e-3 and ej <= 9e-3, f"long: M_irr falls by at most {f:.4%} (0.3 %), J off by at most {ej:.4%} from t = 25 on (0.9 %)")
    return out


if __name__ == "__main__":
    runs = [h5py.File(p, "r") for p in sys.argv[1:3]]
    r = judge(*runs)
    for k, ok, text in r:
        print(f"{k}: {'met' if ok else 'MISSED'}: {text}")
    for name, f in zip(("fine", "long"), runs):
        t, m, j = horizon(f, "level7")
        print(f"\n{name}\n t        M_irr    J        H_rms")
        for i in range(0, len(t), 6):
            print(f"{t[i]:8.3f} {m[i]:.6f} {j[i]:.6f} {f['constraints']['H_rms'][i]:.3e}")
