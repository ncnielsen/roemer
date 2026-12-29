"""Judges the run of PLAN.md, section 7, once: judge3.py fine006.h5 fine.h5 (the fine run of runs-2, whose numbers are known).
Written on 29 December 2026, before the numbers of the run were read. The horizon is read on level 9 (`horizon_2`), beside it on 10 and 8."""
import sys
import h5py, numpy as np

M0, J0 = 0.878233, 0.84


def horizon(f, name):
    h = f[name]
    m, j = np.abs(h["M_irr"][:]), np.abs(h["J_akv"][:])
    bad = ~np.isfinite(m) | (m == 0) | ~np.isfinite(j)
    return h["t"][:], np.where(bad, np.nan, m), np.where(bad, np.nan, j)


def shell(f, t):
    c = f["constraints"]
    k = int(np.argmin(abs(c["t"][:] - t)))
    assert abs(c["t"][k] - t) < 1e-6, "no output at this time"
    return float(c["H_rms"][k])


def most(x):
    return float("inf") if np.isnan(x).any() else float(np.max(x))


def judge(new, fine):
    out = []
    say = lambda k, ok, text: out.append((k, bool(ok), text))
    t, m, j = horizon(new, "horizon_2")
    t10, m10, _ = horizon(new, "horizon_1")
    assert abs(t[0]) < 1e-9 and abs(t[-1] - 98.304) < 1e-6 and len(t) == 33 and np.allclose(t, t10, atol=1e-9), (t[0], t[-1], len(t))
    em, ej = abs(m[0] / M0 - 1), abs(j[0] / J0 - 1)
    say("e", em <= 5e-4 and ej <= 1e-3, f"at the start M_irr off by {em:.2e} (5e-4), J by {ej:.2e} (1e-3)")
    dj = most(abs(j / J0 - 1))
    say("f", dj <= 3.3e-4, f"J off by at most {dj:.2e} (3.3e-4)")
    fall = 1 - m / np.maximum.accumulate(m)
    scatter = np.nan_to_num(abs(m10 / m - 1), nan=0.0)          # an output without a horizon on level 10 allows nothing more
    allowed = np.maximum(3e-5, scatter)
    k = int(np.nanargmax(fall - allowed))
    say("g", not np.isnan(fall).any() and (fall <= allowed).all(), f"M_irr falls by at most {most(fall):.2e}; closest to its limit at t = {t[k]:.1f}: {fall[k]:.2e} (allowed {allowed[k]:.2e})")
    for at in (49.152, 98.304):
        a, b = shell(new, at), shell(fine, at)
        say("h", a < b, f"H_rms at t = {at}: {a:.3e}, in the fine run {b:.3e}")
    return out


if __name__ == "__main__":
    new, fine = (h5py.File(p, "r") for p in sys.argv[1:3])
    result = judge(new, fine)
    for k, ok, text in result:
        print(k, "met   " if ok else "MISSED", text)
    print("VERDICT:", "passed" if all(ok for _, ok, _ in result) else "failed")
    print("Reported, not judged:")
    for n, l in (("horizon_1", 10), ("horizon_2", 9), ("horizon_3", 8)):
        t, m, j = horizon(new, n)
        print(f"   level {l}: M_irr {m[0]:.6f} to {m[-1]:.6f}, largest {np.nanmax(m):.6f}; J {j[0]:.6f} to {j[-1]:.6f}; without a horizon {int(np.isnan(m).sum())} of {len(m)}")
    print("   H_rms, this run and the fine one:", ", ".join(f"t = {x}: {shell(new, x):.2e} {shell(fine, x):.2e}" for x in (3.072, 24.576, 49.152, 73.728, 98.304)))
