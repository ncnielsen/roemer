#!/usr/bin/env python3
"""The R1 binary's (2,2) mode against SXS:BBH:1132 at three resolutions (roadmap 2g-c): figures and numbers.

    python3 -I benchmarks/tools/plot_r1_vs_catalogue.py SXS1132_H22.txt [--mass 1.010] [--out DIR]

SXS1132_H22.txt: t, Re h22, Im h22 of SXS:BBH:1132 (see compare_catalogue.py; not in the repository, CC BY 4.0).
Reads verification/orbiting-binary/results/binary_r1{,m,f}_waves.csv; writes to DIR (default that directory)
r1_vs_sxs1132.png (the finest run against SXS), r1_vs_sxs1132_convergence.png (the three resolutions) and
r1_vs_sxs1132.csv (the numbers of compare_catalogue.py per resolution).
"""
import argparse
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import compare_catalogue as cc

HERE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "verification", "orbiting-binary", "results")
RUNS = [("binary_r1", "M/32", 32), ("binary_r1m", "M/38", 38), ("binary_r1f", "M/48", 48)]
BLUES = ["#84b9f3", "#2370cd", "#0e3d7e"]  # ordinal ramp, coarse to fine (validated)
REF, INK, MUTED = "#4a4a4a", "#1f1f1f", "#6b6b6b"
BEFORE, AFTER = 150.0, 30.0


def style(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(MUTED)
    ax.tick_params(colors=MUTED, labelcolor=INK, labelsize=10)
    ax.grid(color="#e6e6e6", linewidth=0.8)
    ax.set_axisbelow(True)


def aligned(r, tc, xc):
    """The catalogue on our time axis (t from our peak) after the best shift and phase: (t, x)."""
    return tc - r["t_peak_cat"] - r["shift"], xc * np.exp(1j * r["phase"])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("catalogue")
    ap.add_argument("--mass", type=float, default=1.010)
    ap.add_argument("--out", default=HERE)
    a = ap.parse_args()
    tc, hc, pc = cc.catalogue(a.catalogue)
    runs, rows = [], []
    for name, label, n in RUNS:
        u, h, p = cc.ours(os.path.join(HERE, name + "_waves.csv"), a.mass)
        rh, rp = cc.compare(u, h, tc, hc, BEFORE, AFTER), cc.compare(u, p, tc, pc, BEFORE, AFTER)
        hi = min(30.0, u[-1] - rp["t_peak"])
        (w, g), (wc, gc) = cc.ringdown(u - rp["t_peak"], p, 10.0, hi), cc.ringdown(tc - rp["t_peak_cat"], pc, 10.0, hi)
        runs.append((label, n, u, h, p, rh, rp))
        rows.append([label, rh["amp"], rh["amp_cat"], rh["t_peak"], rh["f_peak"], rh["f_peak_cat"], rh["mismatch"],
                     rp["amp"], rp["amp_cat"], rp["t_peak"], rp["f_peak"], rp["f_peak_cat"], rp["mismatch"],
                     rp["t_peak"] - rh["t_peak"], rp["t_peak_cat"] - rh["t_peak_cat"], w, wc, g, gc])
    head = ("spacing,h_peak,h_peak_sxs,h_peak_u,h_f_peak,h_f_peak_sxs,h_mismatch,psi4_peak,psi4_peak_sxs,psi4_peak_u,"
            "psi4_f_peak,psi4_f_peak_sxs,psi4_mismatch,h_before_psi4_peak,h_before_psi4_peak_sxs,"
            "ringdown_omega,ringdown_omega_sxs,ringdown_rate,ringdown_rate_sxs")
    with open(os.path.join(a.out, "r1_vs_sxs1132.csv"), "w") as f:
        f.write(head + "\n")
        for r in rows:
            f.write(r[0] + "," + ",".join(f"{x:.6g}" for x in r[1:]) + "\n")
        f.write("# units of M = M1 + M2 = %.3f (code); windows [-%g, +%g] M about each peak; SXS:BBH:1132v3.0 Lev4,"
                " extrapolated N=2 (doi:10.26138/SXS:BBH:1132v3.0, CC BY 4.0)\n" % (a.mass, BEFORE, AFTER))

    # figure 1: the finest run against SXS, strain and Psi4
    label, n, u, h, p, rh, rp = runs[-1]
    fig, axs = plt.subplots(2, 1, figsize=(10, 6.6), dpi=100, sharex=True)
    panels = ((axs[0], h, rh, hc, "r h₂₂ / M", "strain"), (axs[1], p, rp, pc, "r M Ψ₄,₂₂", "Ψ₄"))
    for ax, x, r, xc, name, unit in panels:
        t, y = aligned(r, tc, xc)
        s = (t >= u[0] - r["t_peak"]) & (t <= u[-1] - r["t_peak"] + 5)
        ax.plot(t[s], np.abs(y[s]), color=REF, lw=2, ls=(0, (4, 2)))
        ax.plot(t[s], y[s].real, color=REF, lw=1.2, alpha=0.75)
        x = np.conj(x) if r["conj"] else x
        ax.plot(u - r["t_peak"], np.abs(x), color=BLUES[2], lw=2)
        ax.plot(u - r["t_peak"], x.real, color=BLUES[1], lw=1.2)
        style(ax)
        ax.set_ylabel(name, color=INK, fontsize=11)
        ax.set_title(f"{unit}: mismatch {r['mismatch']:.1e} over [{-BEFORE:g}, {r['window'][1]:.0f}] M,"
                     f" peak amplitude ratio {r['amp'] / r['amp_cat']:.3f}", loc="left", color=INK, fontsize=11)
    axs[0].plot([], [], color=BLUES[2], lw=2, label=f"this code, {label}: |·|")
    axs[0].plot([], [], color=BLUES[1], lw=1.2, label="this code: real part")
    axs[0].plot([], [], color=REF, lw=2, ls=(0, (4, 2)), label="SXS:BBH:1132: |·|")
    axs[0].plot([], [], color=REF, lw=1.2, alpha=0.75, label="SXS:BBH:1132: real part")
    axs[0].legend(loc="upper left", frameon=False, fontsize=10, ncol=2)
    axs[1].set_xlabel("time from the peak (M), each quantity aligned at its own peak, best time shift and phase",
                      color=INK, fontsize=11)
    axs[1].set_xlim(-160, 40)
    fig.suptitle("Equal-mass binary R1 (Brügmann et al. 2008), the (2,2) mode against the SXS catalogue",
                 x=0.01, ha="left", color=INK, fontsize=13)
    fig.tight_layout()
    fig.savefig(os.path.join(a.out, "r1_vs_sxs1132.png"), facecolor="white")

    # figure 2: convergence: Psi4 phase difference against SXS over time; mismatch against the spacing
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(10, 4.2), dpi=100, gridspec_kw=dict(width_ratios=[1.7, 1]))
    for (label, n, u, h, p, rh, rp), col in zip(runs, BLUES):
        t, y = aligned(rp, tc, pc)
        tt = u - rp["t_peak"]
        s = (tt >= -100) & (tt <= rp["window"][1])
        yy = np.interp(tt[s], t, y.real) + 1j * np.interp(tt[s], t, y.imag)
        x = np.conj(p[s]) if rp["conj"] else p[s]
        dphi = np.unwrap(np.angle(x * np.conj(yy)))
        k = 9  # running mean over 9 samples (~9 M): our extrapolated Psi4 is noisy where it is small
        a1.plot(tt[s][k // 2:-(k // 2)], np.convolve(dphi, np.ones(k) / k, "valid"), color=col, lw=2, label=label)
    a1.axhline(0, color=MUTED, lw=0.8)
    style(a1)
    a1.set_xlabel("time from the Ψ₄ peak (M)", color=INK, fontsize=11)
    a1.set_ylabel("Ψ₄,₂₂ phase minus SXS (rad, 9 M mean)", color=INK, fontsize=11)
    a1.legend(frameon=False, fontsize=10, title="finest spacing", title_fontsize=10)
    a1.set_title("phase difference after alignment", loc="left", color=INK, fontsize=11)
    ns = np.array([r[1] for r in runs], dtype=float)
    mp = np.array([r[6]["mismatch"] for r in runs])
    mh = np.array([r[5]["mismatch"] for r in runs])
    a2.loglog(ns, mp, "o-", color=BLUES[2], lw=2, ms=8, label="Ψ₄")
    a2.loglog(ns, mh, "s-", color=REF, lw=2, ms=8, label="strain")
    ref = mp[0] * (ns / ns[0]) ** -4
    a2.loglog(ns, ref, color=MUTED, lw=1, ls=":", label="∝ Δx⁴ (phase error ∝ Δx²)")
    a2.set_xticks(ns, [r[0] for r in runs])
    a2.minorticks_off()
    style(a2)
    a2.set_xlabel("finest spacing", color=INK, fontsize=11)
    a2.set_ylabel(f"mismatch over [−{BEFORE:g}, peak + ~26] M", color=INK, fontsize=11)
    a2.legend(frameon=False, fontsize=10, loc="center right")
    a2.set_title("mismatch against SXS", loc="left", color=INK, fontsize=11)
    fig.tight_layout()
    fig.savefig(os.path.join(a.out, "r1_vs_sxs1132_convergence.png"), facecolor="white")
    for r in rows:
        print(r[0], " ".join(f"{x:.4g}" for x in r[1:]))


if __name__ == "__main__":
    main()
