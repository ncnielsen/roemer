#!/usr/bin/env python3
"""The 0.10 release gate (D23) for the frontier run: G1-G5 of ../README.md, computed from the run's output file.

Usage:
    gate_check.py RUN.h5 [--t-end 6720] [--out DIR] [--mass M] [--order 1] [--omega0 W] [--f2-radius 100]

RUN.h5 is the run's `<name>.h5` (the series `waves`, `magnetic`, `neutrinos`, `constraints`, `horizon`, `fluid`,
`track`). --t-end is the end of the window the gate is judged on, in code units (G M_sun/c^3); default 6720, about
15 ms after the merger (the Author's decision of 19 Dec 2026, README "Coarse run window"). For the full run give
--t-end 9800. The script writes `gate.md` (the table, also printed) and one PNG per criterion into --out
(default: ./gate_out).

Units. The run is in G = c = M_sun = 1. One time unit is G M_sun/c^3 = 1.32712440018e20 m^3 s^-2 / c^3
= 4.92549e-6 s = 4.92549e-3 ms, so the README's t = 3574 (merger) is 17.60 ms, t = 6720 is 33.10 ms and t = 9800
is 48.27 ms. Energies: M_sun c^2 = 1.98841e33 g x c^2 = 1.78709e54 erg (the run file's e_mag comment uses the
same, 1.787e54). E_mag in the `magnetic` series is in M_sun c^2. The `neutrinos` series' luminosities are written
in erg/s already (docs/guide/src/neutrinos.md); ν_x there is the four heavy species together, so our total
L_nue + L_anue + L_nux is the paper's total (which counts its single-species L_νx four times, README).
The waves are the Ψ4 modes ψ_lm on coordinate spheres r = 100, 150, 200, 300 (not multiplied by r).

Concrete readings of the README's criteria (where it leaves room, this is what the script tests):

Merger time t_m. The time of the largest |h_22| (README, "the merger is the time of the largest strain"). h_22 is
obtained as `roemer waves` does it (solver/src/analysis/waveforms.rs): areal radius R = r (1 + M/2r)^2, tortoise
r* = R + 2M ln(R/2M - 1), retarded time u = t - r*; R ψ_22 is interpolated to common u and fitted at each u by a
polynomial in 1/R (order --order, default 1: the r = 300 sphere has only about 4-6 points per wavelength near the
merger and f2, and order 2 follows its damping too readily); h is the fixed-frequency integral of the extrapolated
ψ (cut-off ω0, default 0.01 as `roemer waves`). The largest |R h_22| is searched where every radius has data and
at least 150 M after the series' start, 300 M before its end, and at u >= 300 (the periodic FFI is unreliable at the ends, and
the junk radiation of the first ~300 M can exceed the merger's amplitude when ω0 is small). t_m is that u: a
source-frame time, comparable with the paper's 17.6 ms (its detector time less R_D/c, README). The same t_m (in
coordinate time) is used for the post-merger windows of G1, G4 and G5, since u is the time at the source.

G1  (a) the run reached the window's end: every series ends no earlier than t_end minus one of its sample
    intervals; (b) no apparent horizon: the `horizon` series has no finite M_irr; (c) H_rms on the common region
    bounded after the merger: finite everywhere, the largest H_rms after t_m at most 10x the median before t_m,
    and no secular growth: a straight-line fit to H_rms over the last half of [t_m, t_end] changes by less than
    +50 % of the mean H_rms of that half across the half (slope x half length / mean < 0.5).
G2  (a) t_m in ms against 17.6 +- 0.5 ms; (b) orbits before the merger, from the phase of h_22 (orbits =
    Δφ_22/4π from 150 M after the extrapolated series' first u (u ≈ 36 for these radii) to t_m; the junk
    radiation before that is left out) and from the stars'
    tracks (the phase of x2 - x1 at t_m): "5-6 orbits" read as 4.5 <= N < 6.5 (rounds to 5 or 6).
G3  f2 = the peak of the characteristic strain 2f |h~(f)| in 1.8-4.5 kHz, h~ the Fourier transform of the strain
    over u - t_m in [0.5 ms, u_end - t_m], u_end the last retarded time of the sphere used, i.e.
    t_end - r*(r): the window to the end of the gate's window less the retardation. The spectrum combines all
    l = 2, 3 modes in quadrature, |h~|^2 = Σ_lm |h~_lm|^2 (the angle-integrated power: the paper's Fig. 4 plots
    "all l = 2, 3 modes" without saying how they are combined; the peak's frequency does not depend on the
    weighting, the 22 mode dominates). By default the strain at r = 100 (--f2-radius), not the extrapolated one:
    README deviation 10, r = 100 has about 18 points per wavelength of f2, r = 300 about 4, so the extrapolation
    is biased at f2; the other radii and the extrapolated strain are reported as a check. h~ is computed from
    the segment of R ψ_lm itself, h~(f) = -ψ~(f)/(2πf)^2 (the FFI over the whole series wraps the junk
    radiation of the start into the last ~1.5 ms, which would enter the window). A Tukey window
    (α = 0.1) tapers the segment's ends; zero padding to 2^16 samples and a parabola through the three highest
    bins locate the peak. The window is shorter than the README's [0.5, 28] ms (the 15 ms gate), so f2's
    resolution is about 1/T, with T the segment's length (printed).
G4  (a) max E_mag over [t_m, t_m + 3 ms] / E_mag(t_m) >= 4; (b) E_mag at t_m + 4 ms (mean over +-0.25 ms) in
    0.7-6 x 10^50 erg; (c) "keeps growing to 15 ms": E_mag(t_m + 15 ms) > E_mag(t_m + 4 ms) (means over +-0.25
    ms) and the straight-line fit over [t_m + 4, t_m + 15] ms has a positive slope. Each part needs its time
    inside [0, t_end], otherwise it is NOT-IN-WINDOW.
G5  (a) total luminosity through r = 501.1 at t_m + 10 ms (mean over +-0.25 ms) within a factor 2 of 3-4 x 10^53
    erg/s, i.e. in [1.5, 8] x 10^53 erg/s; the time axis is t - t_m with no further shift: our sphere is at the
    paper's 740 km, so the luminosities are compared at the same radius and the same t - t_merge (whether the
    paper's Fig. 15 shifts by R_D/c is not stated). (a') the peak of the total over [t_m, t_m + 10 ms], the
    reading of the decision of 19 Dec ("G5 uses the luminosity peak"), against the same band; reported, and it
    gates together with (a). (b) the 25 ms point, 2.5 x 10^53 x/÷ 2, and (c) L_anue > L_nue > L_nux/4 at the end
    of the run: for the 30 ms run (t_end >= t_m + 25 ms and t_end >= 9800); otherwise NOT-IN-WINDOW.

A criterion's overall status is FAIL if any evaluated part fails, PASS if every part passes, and INCOMPLETE when
the evaluated parts pass and some are NOT-IN-WINDOW. The reference numbers are the README's (which cites
Wen et al. 2026, arXiv:2605.30548v2); none is set here.
"""
import argparse
import os
import re
import sys

import h5py
import numpy as np

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

T_MS = 4.925490947e-3          # G M_sun / c^3 in ms
ERG = 1.78709e54               # M_sun c^2 in erg
REF_TM_MS, TOL_TM_MS = 17.6, 0.5
REF_F2_KHZ, TOL_F2_KHZ = 2.84, 0.10
L_REF_10 = (3e53, 4e53)        # erg/s, Fig. 15 at its peak within 10 ms
L_REF_25 = 2.5e53
EDGE = 150.0                   # M: the FFI's unreliable ends
EDGE_END = 300.0               # M: the FFI wraps the start's junk into the last ~1.5 ms
EDGE_START = 300.0             # M: the junk radiation and the FFI's start, left out of the merger search


def series(f, name):
    g = f[name]
    return {k: g[k][:] for k in g}


def areal(r, m):
    return r * (1.0 + m / (2.0 * r)) ** 2


def tortoise(r_a, m):
    return r_a + 2.0 * m * np.log(r_a / (2.0 * m) - 1.0)


def ffi(psi, dt, omega0):
    """Twice-integrated ψ by fixed-frequency integration (as solver/src/analysis/psi4.rs, ffi_integrals)."""
    n = len(psi)
    c = np.fft.fft(psi)
    w = 2 * np.pi * np.fft.fftfreq(n, dt)
    wp = np.where(np.abs(w) >= omega0, w, np.where(w < 0, -omega0, omega0))
    return np.fft.ifft(-c / wp ** 2)


def mode(w, r, l, m):
    return w[f"r{r:g}_l{l}m{m}_re"] + 1j * w[f"r{r:g}_l{l}m{m}_im"]


def radii_of(w):
    return sorted({float(k.split("_")[0][1:]) for k in w if k.startswith("r")})


def extrapolate(t, w, radii, l, m, mass, order):
    """R ψ_lm at null infinity on the outermost sphere's u samples covered by every radius (roemer waves' method)."""
    ra = np.array([areal(r, mass) for r in radii])
    rs = tortoise(ra, mass)
    outer = int(np.argmax(radii))
    u_out = t - rs[outer]
    ok = np.ones_like(u_out, bool)
    vals = []
    for k, r in enumerate(radii):
        u_k = t - rs[k]
        ok &= (u_out >= u_k[0]) & (u_out <= u_k[-1])
        y = ra[k] * mode(w, r, l, m)
        vals.append(np.interp(u_out, u_k, y.real) + 1j * np.interp(u_out, u_k, y.imag))
    vals = np.array(vals)[:, ok]
    a = np.vander(1.0 / ra, order + 1, increasing=True)
    coef, *_ = np.linalg.lstsq(a, vals, rcond=None)
    return u_out[ok], coef[0]


def window_mean(t, y, t0, half=0.25 / T_MS):
    sel = (t >= t0 - half) & (t <= t0 + half)
    return float(np.mean(y[sel])) if sel.any() else float(np.interp(t0, t, y))


def overall(parts):
    st = [p["status"] for p in parts]
    if "FAIL" in st:
        return "FAIL"
    if all(s == "PASS" for s in st):
        return "PASS"
    return "INCOMPLETE"


def status(ok):
    return "PASS" if ok else "FAIL"


def spectrum(u, psi_modes, u0, u1):
    """Characteristic strain 2f|h~(f)| of R ψ_lm combined in quadrature over u in [u0, u1], h~ = -ψ~/(2πf)^2;
    returns (f kHz, hc, T ms)."""
    from scipy.signal.windows import tukey
    sel = (u >= u0) & (u <= u1)
    du = u[1] - u[0]
    n = sel.sum()
    win = tukey(n, 0.1)
    nfft = max(1 << 16, 1 << int(np.ceil(np.log2(n))))
    f = np.fft.fftfreq(nfft, du)
    p = np.zeros(nfft)
    for psi in psi_modes:
        p += np.abs(np.fft.fft(psi[sel] * win, nfft) * du) ** 2
    pos = f > 0
    f_khz = f[pos] / T_MS            # 1/M -> 1/ms = kHz
    htilde = np.sqrt(p[pos]) / (2 * np.pi * f[pos]) ** 2
    return f_khz, 2 * f[pos] * htilde, n * du * T_MS


def peak(f, hc, lo=1.8, hi=4.5):
    sel = np.where((f >= lo) & (f <= hi))[0]
    i = sel[np.argmax(hc[sel])]
    y0, y1, y2 = np.log(hc[i - 1:i + 2])
    d = 0.5 * (y0 - y2) / (y0 - 2 * y1 + y2)
    return f[i] + d * (f[1] - f[0])


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("file")
    ap.add_argument("--t-end", type=float, default=6720.0)
    ap.add_argument("--out", default="gate_out")
    ap.add_argument("--mass", type=float, default=None, help="M_ADM (default: from the file's `star` attribute)")
    ap.add_argument("--order", type=int, default=1)
    ap.add_argument("--omega0", type=float, default=0.01, help="FFI cut-off for h_22 (keep >= ~0.01: lower drifts)")
    ap.add_argument("--f2-radius", type=float, default=100.0)
    a = ap.parse_args(argv)
    os.makedirs(a.out, exist_ok=True)
    f = h5py.File(a.file, "r")
    mass = a.mass
    if mass is None:
        mm = re.search(r"M_ADM = ([0-9.]+)", f.attrs.get("star", b"").decode())
        mass = float(mm.group(1)) if mm else 2.7
    t_end = a.t_end
    rows, notes = [], []

    def row(g, what, value, ref, st):
        rows.append((g, what, value, ref, st))
        return {"status": st}

    # ---------------- waves: strain, merger time
    w = series(f, "waves")
    t = w["t"]
    dt = float(np.median(np.diff(t)))
    tt = np.arange(t[0], t[-1] + 0.5 * dt, dt)           # even samples (the observers' are even already)
    w = {k: np.interp(tt, t, v) for k, v in w.items()}
    t = tt
    radii = radii_of(w)
    u_x, rpsi22 = extrapolate(t, w, radii, 2, 2, mass, a.order)
    rh22 = ffi(rpsi22, dt, a.omega0)
    amp = np.abs(rh22)
    sel = (u_x >= max(u_x[0] + EDGE, EDGE_START)) & (u_x <= u_x[-1] - EDGE_END)
    i_m = np.where(sel)[0][np.argmax(amp[sel])]
    t_m = float(u_x[i_m])
    # per radius: R h_22 against u
    per_r = {}
    for r in radii:
        ra = areal(r, mass)
        u_r = t - tortoise(ra, mass)
        h = ffi(ra * mode(w, r, 2, 2), dt, a.omega0)
        s = (u_r >= max(u_r[0] + EDGE, EDGE_START)) & (u_r <= u_r[-1] - EDGE_END)
        j = np.where(s)[0][np.argmax(np.abs(h[s]))]
        per_r[r] = (u_r, h, float(u_r[j]))

    # ---------------- G1
    g1 = []
    ends = {}
    for name in ["fluid", "magnetic", "neutrinos", "waves", "track", "constraints", "horizon"]:
        if name in f:
            ts = f[name]["t"][:]
            ends[name] = (float(ts[-1]), float(np.median(np.diff(ts))))
    reached = all(e + d >= t_end for e, d in ends.values())
    last = min(ends[n][0] for n in ("fluid", "magnetic", "neutrinos", "waves", "track") if n in ends)
    g1.append(row("G1a", "series reach the window's end", f"last t = {last:.0f} ({last * T_MS:.2f} ms); constraints {ends['constraints'][0]:.0f}, horizon {ends['horizon'][0]:.0f}",
                  f"t_end = {t_end:.0f} ({t_end * T_MS:.2f} ms)", status(reached)))
    hz = series(f, "horizon")
    found = np.isfinite(hz["M_irr"]) & (hz["t"] <= t_end)
    fl = series(f, "fluid")
    win = fl["t"] <= t_end
    g1.append(row("G1b", "no apparent horizon",
                  (f"found at t = {hz['t'][found][0]:.0f}" if found.any() else f"none in {int((hz['t'] <= t_end).sum())} searches")
                  + f"; min α_c = {fl['alpha_c'][win].min():.3f}", "none (long-lived remnant)", status(not found.any())))
    c = series(f, "constraints")
    cw = c["t"] <= t_end
    ct, ch = c["t"][cw], c["H_rms"][cw]
    pre, post = ch[ct < t_m], ch[ct >= t_m]
    tpost = ct[ct >= t_m]
    finite = np.all(np.isfinite(ch))
    ratio = post.max() / np.median(pre) if len(post) and len(pre) else np.nan
    mid = t_m + 0.5 * (min(t_end, ct[-1]) - t_m)
    half = tpost >= mid
    if half.sum() >= 3:
        sl, ic = np.polyfit(tpost[half], post[half], 1)
        growth = sl * (tpost[half][-1] - tpost[half][0]) / post[half].mean()
    else:
        sl, ic, growth = np.nan, np.nan, np.nan
    okh = finite and ratio <= 10 and (np.isfinite(growth) and growth < 0.5)
    g1.append(row("G1c", "H_rms (common region) bounded after the merger",
                  f"max post/median pre = {ratio:.2f}; last-half linear change = {growth * 100:+.0f} %"
                  f" ({half.sum()} samples)", "finite, ≤ 10×, < +50 %", status(okh)))
    fig, ax = plt.subplots(3, 1, figsize=(7, 7), sharex=True)
    ax[0].semilogy(ct * T_MS, ch, ".-")
    if np.isfinite(sl):
        ax[0].plot(tpost[half] * T_MS, sl * tpost[half] + ic, "r-", label="fit, last half")
        ax[0].legend()
    ax[0].set_ylabel("H_rms (level 7)")
    ax[1].plot(fl["t"] * T_MS, fl["alpha_c"])
    ax[1].set_ylabel("α at the centre")
    ax[2].plot(fl["t"] * T_MS, fl["rho_max"])
    ax[2].set_ylabel("ρ_max (code)")
    ax[2].set_xlabel("t (ms)")
    for x in ax:
        x.axvline(t_m * T_MS, color="k", ls=":", lw=1)
        x.axvline(t_end * T_MS, color="grey", ls="--", lw=1)
    fig.suptitle("G1: constraints, lapse, density (dotted: merger; dashed: window end)")
    fig.tight_layout()
    fig.savefig(os.path.join(a.out, "g1_constraints.png"), dpi=110)
    plt.close(fig)

    # ---------------- G2
    g2 = []
    tm_ms = t_m * T_MS
    spread = [v[2] * T_MS for v in per_r.values()]
    g2.append(row("G2a", f"merger (largest |h22|, extrapolated, order {a.order})",
                  f"{tm_ms:.2f} ms (t = {t_m:.0f}); per radius {', '.join(f'{x:.2f}' for x in spread)} ms",
                  f"{REF_TM_MS} ± {TOL_TM_MS} ms", status(abs(tm_ms - REF_TM_MS) <= TOL_TM_MS)))
    ph = np.unwrap(np.angle(rh22))
    s0 = np.argmin(np.abs(u_x - (u_x[0] + EDGE)))
    orb_gw = abs(ph[i_m] - ph[s0]) / (4 * np.pi)
    tr = series(f, "track")
    tph = np.unwrap(np.arctan2(tr["y2"] - tr["y1"], tr["x2"] - tr["x1"]))
    sep = np.hypot(tr["x2"] - tr["x1"], tr["y2"] - tr["y1"])
    orb_tr = abs(np.interp(t_m, tr["t"], tph) - tph[0]) / (2 * np.pi)
    g2.append(row("G2b", "orbits before the merger",
                  f"{orb_tr:.2f} (tracks); {orb_gw:.2f} (h22 phase from u = {u_x[s0]:.0f})", "5–6 (4.5 ≤ N < 6.5)",
                  status(4.5 <= orb_tr < 6.5)))
    fig, ax = plt.subplots(2, 1, figsize=(7, 6))
    for r, (u_r, h, _) in per_r.items():
        ax[0].plot(u_r * T_MS, np.abs(h), lw=0.8, label=f"r = {r:g}")
    ax[0].plot(u_x * T_MS, amp, "k", lw=1.4, label=f"extrapolated (order {a.order})")
    ax[0].axvline(tm_ms, color="k", ls=":")
    ax[0].axvspan(REF_TM_MS - TOL_TM_MS, REF_TM_MS + TOL_TM_MS, color="g", alpha=0.15, label="17.6 ± 0.5 ms")
    ax[0].set_xlabel("retarded time u (ms)")
    ax[0].set_ylabel("|R h22|")
    ax[0].legend(fontsize=7)
    ax[1].plot(tr["t"] * T_MS, sep)
    ax[1].set_xlabel("t (ms)")
    ax[1].set_ylabel("separation of the tracks")
    ax[1].axvline(tm_ms, color="k", ls=":")
    fig.suptitle("G2: merger time")
    fig.tight_layout()
    fig.savefig(os.path.join(a.out, "g2_merger.png"), dpi=110)
    plt.close(fig)

    # ---------------- G3
    g3 = []
    lm = [(l, m) for l in (2, 3) for m in range(-l, l + 1)]
    f2s, spec_main = {}, None
    for r in radii:
        ra = areal(r, mass)
        u_r = t - tortoise(ra, mass)
        u_end_r = min(t_end, t[-1]) - tortoise(ra, mass)
        ps = [ra * mode(w, r, l, m) for l, m in lm]
        fk, hc, T = spectrum(u_r, ps, t_m + 0.5 / T_MS, u_end_r)
        f2s[r] = peak(fk, hc)
        if r == a.f2_radius:
            spec_main = (fk, hc, T, u_end_r)
    px = []
    for l, m in lm:
        u_e, rp = extrapolate(t, w, radii, l, m, mass, a.order)
        px.append(rp)
    fkx, hcx, _ = spectrum(u_e, px, t_m + 0.5 / T_MS, u_e[-1] - (t[-1] - min(t_end, t[-1])))
    f2x = peak(fkx, hcx)
    fk, hc, T, u_end_r = spec_main
    f2 = f2s[a.f2_radius]
    g3.append(row("G3", f"f2 (l = 2, 3, r = {a.f2_radius:g}; u − t_m ∈ [0.5, {(u_end_r - t_m) * T_MS:.2f}] ms)",
                  f"{f2:.3f} kHz (resolution 1/T = {1 / T:.2f} kHz); other radii "
                  + ", ".join(f"{r:g}: {v:.3f}" for r, v in f2s.items() if r != a.f2_radius)
                  + f"; extrapolated {f2x:.3f}", f"{REF_F2_KHZ} ± {TOL_F2_KHZ} kHz",
                  status(abs(f2 - REF_F2_KHZ) <= TOL_F2_KHZ)))
    fig, ax = plt.subplots(figsize=(7, 4.5))
    ax.semilogy(fk, hc, label=f"r = {a.f2_radius:g}")
    ax.semilogy(fkx, hcx, lw=0.8, label="extrapolated")
    ax.axvspan(REF_F2_KHZ - TOL_F2_KHZ, REF_F2_KHZ + TOL_F2_KHZ, color="g", alpha=0.2, label="2.84 ± 0.10 kHz")
    ax.axvline(f2, color="k", ls=":", label=f"f2 = {f2:.3f} kHz")
    ax.set_xlim(0.5, 5)
    sel = (fk > 0.5) & (fk < 5)
    ax.set_ylim(hc[sel].max() * 1e-3, hc[sel].max() * 3)
    ax.set_xlabel("f (kHz)")
    ax.set_ylabel("2 f |h~(f)| (R h, l = 2, 3)")
    ax.legend(fontsize=8)
    ax.set_title(f"G3: post-merger spectrum, window {T:.2f} ms")
    fig.tight_layout()
    fig.savefig(os.path.join(a.out, "g3_spectrum.png"), dpi=110)
    plt.close(fig)

    # ---------------- G4
    g4 = []
    mg = series(f, "magnetic")
    te, em = mg["t"], mg["E_mag"] * ERG
    data_end = min(t_end, te[-1])
    e0 = float(np.interp(t_m, te, em))
    t3 = t_m + 3 / T_MS
    if t3 <= data_end:
        s = (te >= t_m) & (te <= t3)
        gr = em[s].max() / e0
        g4.append(row("G4a", "E_mag growth within 3 ms of the merger",
                      f"×{gr:.2f} (E(t_m) = {e0:.2e} erg, max {em[s].max():.2e})", "≥ ×4", status(gr >= 4)))
    else:
        g4.append(row("G4a", "E_mag growth within 3 ms", "—", "≥ ×4", "NOT-IN-WINDOW"))
    t4, t15 = t_m + 4 / T_MS, t_m + 15 / T_MS
    if t4 + 0.25 / T_MS <= data_end:
        e4 = window_mean(te, em, t4)
        g4.append(row("G4b", "E_mag at 4 ms after the merger", f"{e4:.2e} erg", "0.7–6 × 10^50 erg",
                      status(0.7e50 <= e4 <= 6e50)))
    else:
        e4 = None
        g4.append(row("G4b", "E_mag at 4 ms after the merger", "—", "0.7–6 × 10^50 erg", "NOT-IN-WINDOW"))
    if e4 is not None and t15 + 0.25 / T_MS <= data_end:
        e15 = window_mean(te, em, t15)
        s = (te >= t4) & (te <= t15)
        slope = np.polyfit(te[s], em[s], 1)[0]
        g4.append(row("G4c", "E_mag keeps growing to 15 ms", f"E(15 ms) = {e15:.2e} erg, ×{e15 / e4:.2f} on 4 ms; "
                      f"fit slope {'> 0' if slope > 0 else '≤ 0'}", "growing (≈ 10^51 erg at 15 ms, not gating)",
                      status(e15 > e4 and slope > 0)))
    else:
        g4.append(row("G4c", "E_mag keeps growing to 15 ms", "—", "growing", "NOT-IN-WINDOW"))
    fig, ax = plt.subplots(figsize=(7, 4.5))
    ax.semilogy((te - t_m) * T_MS, em)
    ax.axvline(0, color="k", ls=":")
    ax.axvline(3, color="grey", ls=":")
    ax.plot([4, 4], [0.7e50, 6e50], "g-", lw=6, alpha=0.5, label="G4b band at 4 ms")
    ax.plot([15], [1e51], "g^", label="paper ≈ 10^51 erg at 15 ms (Fig. 23)")
    ax.axvline((t_end - t_m) * T_MS, color="grey", ls="--", lw=1)
    ax.set_xlabel("t − t_m (ms)")
    ax.set_ylabel("E_mag (erg)")
    ax.legend(fontsize=8)
    ax.set_title("G4: magnetic energy")
    fig.tight_layout()
    fig.savefig(os.path.join(a.out, "g4_emag.png"), dpi=110)
    plt.close(fig)

    # ---------------- G5
    g5 = []
    nu = series(f, "neutrinos")
    tn = nu["t"]
    key = [k for k in nu if k.endswith("_L_nue") and not k.startswith("r100_")][0].rsplit("_L_", 1)[0]
    L = {s: nu[f"{key}_L_{s}"] for s in ("nue", "anue", "nux")}
    tot = L["nue"] + L["anue"] + L["nux"]
    data_end = min(t_end, tn[-1])
    lo, hi = L_REF_10[0] / 2, L_REF_10[1] * 2
    t10 = t_m + 10 / T_MS
    if t10 + 0.25 / T_MS <= data_end:
        l10 = window_mean(tn, tot, t10)
        s = (tn >= t_m) & (tn <= t10)
        lpk, tpk = tot[s].max(), (tn[s][np.argmax(tot[s])] - t_m) * T_MS
        g5.append(row("G5a", f"total L_ν through {key[1:]} at 10 ms after the merger", f"{l10:.2e} erg/s",
                      "3–4 × 10^53 ×/÷ 2: [1.5, 8] × 10^53", status(lo <= l10 <= hi)))
        g5.append(row("G5a'", "peak of the total within 10 ms", f"{lpk:.2e} erg/s at {tpk:.2f} ms",
                      "[1.5, 8] × 10^53", status(lo <= lpk <= hi)))
    else:
        s = (tn >= t_m) & (tn <= data_end)
        msg = f"so far: peak {tot[s].max():.2e} erg/s at {(tn[s][np.argmax(tot[s])] - t_m) * T_MS:.2f} ms" if s.any() else "—"
        g5.append(row("G5a", "total L_ν at 10 ms after the merger", msg, "[1.5, 8] × 10^53", "NOT-IN-WINDOW"))
    t25 = t_m + 25 / T_MS
    if t25 + 0.25 / T_MS <= data_end:
        l25 = window_mean(tn, tot, t25)
        g5.append(row("G5b", "total L_ν at 25 ms", f"{l25:.2e} erg/s", "2.5 × 10^53 ×/÷ 2",
                      status(L_REF_25 / 2 <= l25 <= L_REF_25 * 2)))
    else:
        g5.append(row("G5b", "total L_ν at 25 ms", "—", "2.5 × 10^53 ×/÷ 2", "NOT-IN-WINDOW"))
    ie = np.searchsorted(tn, data_end, side="right") - 1
    order_now = (L["anue"][ie], L["nue"][ie], L["nux"][ie] / 4)
    txt = f"at t = {tn[ie]:.0f}: ν̄e {order_now[0]:.2e}, νe {order_now[1]:.2e}, νx/4 {order_now[2]:.2e}"
    if t_end >= 9800 and tn[-1] + 8 >= 9800:
        g5.append(row("G5c", "ordering at the end", txt, "L_ν̄e > L_νe > L_νx/4",
                      status(order_now[0] > order_now[1] > order_now[2])))
    else:
        g5.append(row("G5c", "ordering at the end (30 ms run)", txt + " (information)", "L_ν̄e > L_νe > L_νx/4",
                      "NOT-IN-WINDOW"))
    fig, ax = plt.subplots(figsize=(7, 4.5))
    x = (tn - t_m) * T_MS
    for s_, lab in (("nue", "ν_e"), ("anue", "ν̄_e"), ("nux", "ν_x (4 species)")):
        ax.semilogy(x, np.maximum(L[s_], 1e45), lw=0.8, label=lab)
    ax.semilogy(x, np.maximum(tot, 1e45), "k", label="total")
    ax.plot([10, 10], [lo, hi], "g-", lw=6, alpha=0.5, label="G5a band at 10 ms")
    ax.plot([25, 25], [L_REF_25 / 2, L_REF_25 * 2], "b-", lw=6, alpha=0.3, label="G5b band at 25 ms")
    ax.axvline(0, color="k", ls=":")
    ax.axvline((t_end - t_m) * T_MS, color="grey", ls="--", lw=1)
    ax.set_ylim(1e50, 3e54)
    ax.set_xlabel("t − t_m (ms)")
    ax.set_ylabel(f"L through r = {key[1:]} (erg/s)")
    ax.legend(fontsize=8)
    ax.set_title("G5: neutrino luminosities")
    fig.tight_layout()
    fig.savefig(os.path.join(a.out, "g5_neutrinos.png"), dpi=110)
    plt.close(fig)

    # ---------------- report
    m1f = nu.get("m1_failures")
    notes.append(f"File `{os.path.basename(a.file)}`, version {f.attrs.get('version', b'?').decode()} "
                 f"(git {f.attrs.get('git_commit', b'?').decode()}); data to t = {last:.0f} "
                 f"({last * T_MS:.2f} ms, {(last - t_m) * T_MS:.2f} ms after the merger); window end t_end = "
                 f"{t_end:.0f} ({t_end * T_MS:.2f} ms, {(t_end - t_m) * T_MS:.2f} ms after the merger).")
    notes.append(f"Merger t_m = {t_m:.0f} = {tm_ms:.2f} ms (largest |R h22| = {amp[i_m]:.3f}, extrapolated, "
                 f"M = {mass}, ω0 = {a.omega0}).")
    if m1f is not None:
        notes.append(f"M1: {int(m1f[-1])} failures and {int(nu['m1_fallbacks'][-1])} fallbacks (cumulative, last sample).")
    out = ["| | Criterion | Value | Reference | Status |", "|---|---|---|---|---|"]
    for g, wh, v, r, s in rows:
        cells = [x.replace("|", "\\|") for x in (g, wh, v, r)]
        out.append(f"| {cells[0]} | {cells[1]} | {cells[2]} | {cells[3]} | **{s}** |")
    out.append("")
    out.append("| Criterion | Overall |")
    out.append("|---|---|")
    for name, parts in (("G1", g1), ("G2", g2), ("G3", g3), ("G4", g4), ("G5", g5)):
        out.append(f"| {name} | **{overall(parts)}** |")
    out.append("")
    out += [f"- {n}" for n in notes]
    text = "\n".join(out) + "\n"
    print(text)
    with open(os.path.join(a.out, "gate.md"), "w") as fh:
        fh.write(text)
    return 0


if __name__ == "__main__":
    sys.exit(main())
