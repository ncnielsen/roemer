#!/usr/bin/env python3
"""Visualisation: the same unstable star collapsing (left) and migrating (right), side by side on one clock (Study 2).

    python3 verification/unstable-star-collapse/tools/render_pair_film.py COLLAPSE_fields.xmf MIGRATION_fields.xmf OUT
        [--extent 13] [--every 2] [--end 400] [--rho-min 1e-6] [--rho-max 2e-2] [--pixels 1000] [--fps 16]

Each column shows the plane z = 0: the rest-mass density on a logarithmic scale (top) and the lapse from 0 to 1
(bottom), with the same scales in both columns. Frames every --every time units of the shared clock; the
collapse run ends at t = 80, after which its column holds its last frame (the black hole, its horizon drawn).
Sampling as render_fields.py (bicubic through the computed values). Writes OUT.mp4, OUT.webm (if ffmpeg has VP9)
and OUT_poster.png/.webp.
"""
import argparse, os, subprocess, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "benchmarks", "tools"))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import render_fields as rf  # noqa: E402
from render_star_film import horizon_of  # noqa: E402
import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.colors as mcolors  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("collapse"); p.add_argument("migration"); p.add_argument("out")
    p.add_argument("--extent", type=float, default=13.0)
    p.add_argument("--every", type=float, default=2.0)
    p.add_argument("--end", type=float, default=400.0)
    p.add_argument("--rho-min", type=float, default=1e-6)
    p.add_argument("--rho-max", type=float, default=2e-2)
    p.add_argument("--pixels", type=int, default=1000)
    p.add_argument("--fps", type=int, default=16)
    a = p.parse_args()
    col, mig = rf.read_xdmf(a.collapse), rf.read_xdmf(a.migration)
    tc, tm = np.array([t for t, _ in col]), np.array([t for t, _ in mig])
    hor = horizon_of(a.collapse)
    clock = np.arange(0.0, min(a.end, tm[-1]) + 1e-9, a.every)
    bg, fg = "#0a0b10", "#c8ccd4"
    e, W = a.extent, a.pixels
    n = int(0.40 * W)
    fig = plt.figure(figsize=(W / 100, 0.98 * W / 100), facecolor=bg)
    dens = plt.get_cmap("inferno").copy(); dens.set_bad(bg)
    lap = plt.get_cmap("viridis").copy(); lap.set_bad(bg)
    boxes = {(0, 0): [0.06, 0.50, 0.42, 0.40], (1, 0): [0.52, 0.50, 0.42, 0.40],
             (0, 1): [0.06, 0.06, 0.42, 0.40], (1, 1): [0.52, 0.06, 0.42, 0.40]}
    axes, ims, circ = {}, {}, {}
    for (c, r), box in boxes.items():
        ax = fig.add_axes(box); ax.set_axis_off(); ax.set_xlim(-e, e); ax.set_ylim(-e, e)
        if r == 0:
            ims[(c, r)] = ax.imshow(np.full((n, n), a.rho_min), origin="lower", extent=(-e, e, -e, e), cmap=dens,
                                    norm=mcolors.LogNorm(a.rho_min, a.rho_max), interpolation="nearest")
        else:
            ims[(c, r)] = ax.imshow(np.zeros((n, n)), origin="lower", extent=(-e, e, -e, e), cmap=lap, vmin=0, vmax=1,
                                    interpolation="nearest")
        circ[(c, r)] = plt.Circle((0, 0), 1.0, fill=False, lw=1.2, color="white", alpha=0.0); ax.add_patch(circ[(c, r)])
        axes[(c, r)] = ax
    fig.text(0.27, 0.935, "pushed inward: collapse", color=fg, fontsize=12, ha="center")
    fig.text(0.73, 0.935, "left alone: migration", color=fg, fontsize=12, ha="center")
    fig.text(0.015, 0.70, "density", color=fg, fontsize=10, rotation=90, va="center")
    fig.text(0.015, 0.26, "lapse", color=fg, fontsize=10, rotation=90, va="center")
    clk = fig.text(0.5, 0.975, "", color=fg, fontsize=11, ha="center", va="top")
    bar = 5.0
    axes[(1, 1)].plot([e - 1.5 - bar, e - 1.5], [-e + 1.5, -e + 1.5], color="white", lw=1.2, alpha=0.8)
    axes[(1, 1)].text(e - 1.5 - bar / 2, -e + 2.0, f"{bar:.0f} M", color="white", fontsize=8, ha="center", alpha=0.8)

    def draw(k):
        t = clock[k]
        ic = int(np.argmin(np.abs(tc - min(t, tc[-1])))); im = int(np.argmin(np.abs(tm - t)))
        for c, (blocks, tt) in enumerate(((col[ic][1], tc[ic]), (mig[im][1], tm[im]))):
            ims[(c, 0)].set_data(np.clip(rf.composite(blocks, "rho", e, n), a.rho_min, None))
            ims[(c, 1)].set_data(rf.composite(blocks, "alpha", e, n))
        on = hor is not None and min(t, tc[-1]) >= hor[0][0] - 1e-9
        for r in (0, 1):
            if on:
                circ[(0, r)].set_radius(float(np.interp(min(t, tc[-1]), *hor))); circ[(0, r)].set_alpha(0.9)
            else:
                circ[(0, r)].set_alpha(0.0)
        label = f"t = {t:.0f} M"
        if on:
            label += "   white circle: the black hole's horizon"
        clk.set_text(label)
        return list(ims.values()) + [clk]

    at = int(np.argmin(np.abs(clock - 120)))
    draw(at)
    fig.savefig(a.out + "_poster.png", dpi=100, facecolor=bg)
    try:
        from PIL import Image
        Image.open(a.out + "_poster.png").convert("RGB").save(a.out + "_poster.webp", quality=90, method=6)
    except ImportError:
        pass
    rf.save_movie(fig, draw, len(clock), a.out + ".mp4", a.fps)
    if "libvpx-vp9" in subprocess.run(["ffmpeg", "-hide_banner", "-encoders"], capture_output=True, text=True).stdout:
        rf.save_movie(fig, draw, len(clock), a.out + ".webm", a.fps)

if __name__ == "__main__":
    main()
