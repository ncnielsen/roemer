"""Diagnostics of the CCE gate, reported and not judged (plan_cce_gate.md, section 6): both strains rebuilt from their
news by fixed-frequency integration with the same cut-off (removes constant, supertranslation-like offsets and slow
drift from either side), and the (2,2) news aligned at its own peak; the criterion's window start, shift range and
mismatch. usage: cce_gate_diagnostics.py SXS_NPZ_DIR CCE.h5 [CCE.h5 ...]"""
import os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cce_gate as cg

def ffi(t, n, w0):
    om = 2 * np.pi * np.fft.fftfreq(len(t), t[1] - t[0])
    return np.fft.ifft(np.fft.fft(n) / (1j * np.where(np.abs(om) < w0, np.sign(om + 1e-30) * w0, om)))

def main():
    cg.SXS = sys.argv[1]
    rt, ref = cg.load_sxs("Lev5_rhOverM_BondiCce_R0292.h5")
    tg = np.arange(rt[-1] - 1500, rt[-1], 0.1)
    hr = cg.interp(tg, rt, ref[(2, 2)]); nr = np.gradient(hr, tg)
    for w0 in [0.05, 0.067, 0.1]:
        hrf = ffi(tg, nr, w0); pr = cg.peak(tg, hrf)
        for f in sys.argv[2:]:
            u, N = cg.load_ours(f, "news"); n = N[(2, 2)] * cg.M
            h = ffi(u, n, w0); p = cg.peak(u, h)
            T = min(36.0, float(np.floor(u[-1] - p[0] - 5))); g = np.arange(-50, T + 1e-9, 0.1)
            m = cg.mismatch(g, cg.interp(g + p[0], u, h), tg - pr[0], hrf)
            print(f"FFI w0 = {w0}: {f}: [-50, {T:.0f}] M mismatch {m[0]:.2e} (shift {m[1]:+.2f}); peak ratio {p[1] / pr[1]:.4f}")
    pr = cg.peak(tg, nr)
    for f in sys.argv[2:]:
        u, N = cg.load_ours(f, "news"); n = N[(2, 2)] * cg.M; p = cg.peak(u, n)
        T = min(36.0, float(np.floor(u[-1] - p[0] - 5))); g = np.arange(-50, T + 1e-9, 0.1)
        m = cg.mismatch(g, cg.interp(g + p[0], u, n), tg - pr[0], nr)
        print(f"news (2,2) aligned at its peak: {f}: [-50, {T:.0f}] M mismatch {m[0]:.2e} (shift {m[1]:+.2f}); peak ratio {p[1] / pr[1]:.4f}")

if __name__ == "__main__":
    main()
