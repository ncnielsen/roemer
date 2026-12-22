#!/usr/bin/env python3
"""Visualisation of a single star's collapse or migration for the website (Study 2).

    python3 verification/unstable-star-collapse/tools/render_star_film.py RUN_fields.xmf OUT [--extent 10]
        [--rho-min 1e-6] [--rho-max 2e-2] [--at T] [--pixels 900] [--fps 16] [--light]

RUN_fields.xmf: the XDMF file of a `fields` observer with "rho" and "alpha" in the plane z = 0, as written by
runs/collapse_vm001_h025_box12_movie.toml. The run's own HDF5 file beside it (RUN.h5) supplies the apparent
horizon, when the run had a horizon observer.

Two square panels side by side, both showing the plane z = 0 out to --extent (M):
  left:  the rest-mass density on a logarithmic scale, fixed for the whole visualisation (--rho-min to --rho-max);
  right: the lapse α from 0 to 1 (how fast proper time runs compared with far away).
Once the apparent horizon has been found, its mean coordinate radius is drawn as a white circle on both panels.
The values are interpolated with render_fields.py's bicubic sampling, which passes through the computed values.

Writes OUT.mp4 (and OUT.webm when ffmpeg has VP9) plus OUT_poster.png/.webp at time --at (default: the last).
"""
import argparse
import os
import subprocess
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "benchmarks", "tools"))
import render_fields as rf  # noqa: E402

import h5py  # noqa: E402
import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.colors as mcolors  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402


def horizon_of(xdmf):
    """(t, mean radius) of the apparent horizon from RUN.h5 beside RUN_fields.xmf, or None."""
    h5 = xdmf[: -len("_fields.xmf")] + ".h5" if xdmf.endswith("_fields.xmf") else None
    if not h5 or not os.path.exists(h5):
        return None
    with h5py.File(h5, "r") as f:
        if "horizon" not in f:
            return None
        t, r = f["horizon"]["t"][:], f["horizon"]["mean_radius"][:]
    ok = np.isfinite(r) & (r > 0)
    return (t[ok], r[ok]) if ok.any() else None


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("xdmf")
    p.add_argument("out")
    p.add_argument("--extent", type=float, default=10.0)
    p.add_argument("--rho-min", type=float, default=1e-6)
    p.add_argument("--rho-max", type=float, default=2e-2)
    p.add_argument("--at", type=float)
    p.add_argument("--pixels", type=int, default=900, help="pixels across the whole frame")
    p.add_argument("--fps", type=int, default=16)
    p.add_argument("--light", action="store_true")
    a = p.parse_args()

    outputs = rf.read_xdmf(a.xdmf)
    times = np.array([t for t, _ in outputs])
    hor = horizon_of(a.xdmf)
    bg, fg = ("#ffffff", "#333333") if a.light else ("#0a0b10", "#c8ccd4")
    e, w = a.extent, a.pixels
    n = int(0.47 * w)  # pixels per panel
    fig = plt.figure(figsize=(w / 100, 0.56 * w / 100), facecolor=bg)
    axes = [fig.add_axes([0.02, 0.1, 0.47, 0.84]), fig.add_axes([0.51, 0.1, 0.47, 0.84])]
    dens = plt.get_cmap("inferno").copy()
    dens.set_bad(bg)
    lap = plt.get_cmap("viridis").copy()
    lap.set_bad(bg)
    ims = [axes[0].imshow(np.full((n, n), a.rho_min), origin="lower", extent=(-e, e, -e, e), cmap=dens,
                          norm=mcolors.LogNorm(a.rho_min, a.rho_max), interpolation="nearest"),
           axes[1].imshow(np.zeros((n, n)), origin="lower", extent=(-e, e, -e, e), cmap=lap, vmin=0.0, vmax=1.0,
                          interpolation="nearest")]
    circles = []
    for ax, label in zip(axes, ["density (logarithmic)", "lapse α (0 to 1)"]):
        ax.set_axis_off()
        ax.set_xlim(-e, e)
        ax.set_ylim(-e, e)
        ax.text(0, -e * 1.04, label, color=fg, fontsize=9, ha="center", va="top", alpha=0.9)
        c = plt.Circle((0, 0), 1.0, fill=False, lw=1.2, color="white", alpha=0.0)
        ax.add_patch(c)
        circles.append(c)
    bar = 5.0
    x0, y0 = e - 0.08 * 2 * e - bar, -e + 0.06 * 2 * e
    axes[1].plot([x0, x0 + bar], [y0, y0], color="white", lw=1.2, alpha=0.8, solid_capstyle="butt")
    axes[1].text(x0 + bar / 2, y0 + 0.015 * 2 * e, f"{bar:.0f} M", color="white", fontsize=8, ha="center",
                 va="bottom", alpha=0.8)
    clock = fig.text(0.5, 0.965, "", color=fg, fontsize=10, ha="center", va="top", alpha=0.9)

    def draw(k):
        t, blocks = outputs[k]
        rho = rf.composite(blocks, "rho", e, n)
        ims[0].set_data(np.clip(rho, a.rho_min, None))
        ims[1].set_data(rf.composite(blocks, "alpha", e, n))
        label = f"t = {t:.0f} M"
        if hor is not None and t >= hor[0][0] - 1e-9:
            r = float(np.interp(t, *hor))
            for c in circles:
                c.set_radius(r)
                c.set_alpha(0.9)
            label += "   apparent horizon (white circle)"
        else:
            for c in circles:
                c.set_alpha(0.0)
        clock.set_text(label)
        return ims + circles + [clock]

    at = int(np.argmin(np.abs(times - (times[-1] if a.at is None else a.at))))
    draw(at)
    poster = a.out + "_poster.png"
    fig.savefig(poster, dpi=100, facecolor=bg)
    print(f"poster: {poster} ({os.path.getsize(poster) / 1e3:.0f} kB)")
    try:
        from PIL import Image
        Image.open(poster).convert("RGB").save(a.out + "_poster.webp", quality=90, method=6)
    except ImportError:
        pass
    rf.save_movie(fig, draw, len(outputs), a.out + ".mp4", a.fps)
    encoders = subprocess.run(["ffmpeg", "-hide_banner", "-encoders"], capture_output=True, text=True).stdout
    if "libvpx-vp9" in encoders:
        rf.save_movie(fig, draw, len(outputs), a.out + ".webm", a.fps)


if __name__ == "__main__":
    main()
