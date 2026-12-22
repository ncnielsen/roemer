#!/usr/bin/env python3
"""Visualisation of the binary neutron-star merger in the orbital plane, from the inspiral to the black hole (Study 4).

    python3 verification/neutron-star-merger/tools/render_merger_film.py RUN.h5 OUT [--extent 26] [--end T]
        [--rho-min 1e-8] [--rho-max 3e-3] [--at 1632] [--pixels 960] [--fps 6] [--hold 2]

RUN.h5: the run's own HDF5 file, with a `fields` observer (plane z = 0, "rho" and "alpha") whose per-output
files lie in the folder RUN_fields/ beside it (NNNNNN.h5, one group levelL_boxB per refinement box, attribute
"time"); no XDMF file is needed. The run's `horizon` series supplies the apparent horizon (mean coordinate radius);
its centre is taken from a `horizon_centres` attribute of that series when there is one, else the origin.

Two square panels side by side, both showing the plane z = 0 out to --extent (M), as Study 2's visualisations
(verification/unstable-star-collapse/tools/render_star_film.py):
  left:  the rest-mass density on a logarithmic scale fixed for the whole visualisation (--rho-min to --rho-max, inferno);
  right: the lapse α from 0 to 1 (viridis).
Once the apparent horizon has been found, its mean coordinate radius is drawn as a white circle on both panels.
Sampling as benchmarks/tools/render_fields.py (bicubic through the computed values, finest level on top). The
clock gives t in M and in ms (1 M☉ = 4.9255 µs).

Writes OUT.mp4 (H.264, yuv420p, faststart, no audio), OUT.webm (VP9) and OUT_poster.png/.webp at time --at
(default: the merger of the medium run, t ≈ 1632). The last frame is held for --hold seconds.
"""
import argparse
import glob
import os
import shutil
import subprocess
import sys
import tempfile

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "benchmarks", "tools"))
import render_fields as rf  # noqa: E402

import h5py  # noqa: E402
import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.colors as mcolors  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

MS_PER_M = 4.925490947e-3  # G M☉ / c³ in ms


class Box:
    """One refinement box of a per-output fields file, with the interface render_fields.composite expects."""

    def __init__(self, path, name, g):
        self.path, self.name = path, name
        self.level = int(name[len("level"):].split("_")[0])
        self.origin = [float(v) for v in g.attrs["origin_xyz"]]
        self.dx = float(g.attrs["spacing"])
        nz, ny, nx = g[next(iter(g.keys()))].shape
        self.dims = (nx, ny, nz)
        self.items = {k: k for k in g.keys()}

    def plane(self, field):
        with h5py.File(self.path, "r") as f:
            d = np.asarray(f[self.name][field][...], dtype=np.float64)  # [nz][ny][nx]
        normal = self.dims.index(1)
        return np.squeeze(d, axis=2 - normal), normal


def outputs_of(run):
    """[(t, boxes)] from the per-output files in RUN_fields/."""
    folder = run[: -len(".h5")] + "_fields"
    out = []
    for path in sorted(glob.glob(os.path.join(folder, "[0-9]" * 6 + ".h5"))):
        with h5py.File(path, "r") as f:
            out.append((float(f.attrs["time"]), [Box(path, k, f[k]) for k in f.keys() if k.startswith("level")]))
    if not out:
        raise SystemExit(f"no per-output fields files in {folder}")
    return out


def horizon_of(run):
    """(t, mean radius, centres (n, 2)) of the apparent horizon where it was found, or None."""
    with h5py.File(run, "r") as f:
        if "horizon" not in f:
            return None
        h = f["horizon"]
        t, r = h["t"][:], h["mean_radius"][:]
        c = np.zeros((len(t), 2))
        if "horizon_centres" in h.attrs:
            hc = np.asarray(h.attrs["horizon_centres"], dtype=float).reshape(len(t), -1)
            c = hc[:, -3:-1]  # (x, y) of (…, x, y, z)
    ok = np.isfinite(r) & (r > 0)
    return (t[ok], r[ok], c[ok]) if ok.any() else None


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("run")
    p.add_argument("out")
    p.add_argument("--extent", type=float, default=26.0)
    p.add_argument("--end", type=float)
    p.add_argument("--rho-min", type=float, default=1e-8)
    p.add_argument("--rho-max", type=float, default=3e-3)
    p.add_argument("--at", type=float, default=1632.0)
    p.add_argument("--pixels", type=int, default=960, help="pixels across the whole frame")
    p.add_argument("--fps", type=float, default=6.0)
    p.add_argument("--hold", type=float, default=2.0, help="seconds the last frame is held")
    a = p.parse_args()

    outputs = outputs_of(a.run)
    if a.end is not None:
        outputs = [o for o in outputs if o[0] <= a.end + 1e-9]
    times = np.array([t for t, _ in outputs])
    hor = horizon_of(a.run)
    bg, fg = "#0a0b10", "#c8ccd4"
    e, w = a.extent, a.pixels
    hgt = int(round(0.5625 * w / 2)) * 2
    n = int(0.47 * w)
    fig = plt.figure(figsize=(w / 100, hgt / 100), facecolor=bg)
    axes = [fig.add_axes([0.02, 0.08, 0.47, 0.47 * w / hgt]), fig.add_axes([0.51, 0.08, 0.47, 0.47 * w / hgt])]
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
        ax.text(0, -e * 1.03, label, color=fg, fontsize=9, ha="center", va="top", alpha=0.9)
        c = plt.Circle((0, 0), 1.0, fill=False, lw=1.2, color="white", alpha=0.0)
        ax.add_patch(c)
        circles.append(c)
    bar = 10.0
    x0, y0 = e - 0.06 * 2 * e - bar, -e + 0.05 * 2 * e
    axes[1].plot([x0, x0 + bar], [y0, y0], color="white", lw=1.2, alpha=0.8, solid_capstyle="butt")
    axes[1].text(x0 + bar / 2, y0 + 0.015 * 2 * e, f"{bar:.0f} M ≈ {bar * 1.4767:.0f} km", color="white",
                 fontsize=8, ha="center", va="bottom", alpha=0.8)
    clock = fig.text(0.5, 0.975, "", color=fg, fontsize=10, ha="center", va="top", alpha=0.9)

    def draw(k):
        t, boxes = outputs[k]
        rho = rf.composite(boxes, "rho", e, n)
        ims[0].set_data(np.clip(rho, a.rho_min, None))
        ims[1].set_data(rf.composite(boxes, "alpha", e, n))
        label = f"t = {t:.0f} M = {t * MS_PER_M:.2f} ms"
        if hor is not None and t >= hor[0][0] - 1e-9:
            r = float(np.interp(t, hor[0], hor[1]))
            cx, cy = (float(np.interp(t, hor[0], hor[2][:, i])) for i in range(2))
            for c in circles:
                c.set_radius(r)
                c.center = (cx, cy)
                c.set_alpha(0.9)
            label += "   apparent horizon (white circle)"
        else:
            for c in circles:
                c.set_alpha(0.0)
        clock.set_text(label)

    at = int(np.argmin(np.abs(times - a.at)))
    draw(at)
    poster = a.out + "_poster.png"
    fig.savefig(poster, dpi=100, facecolor=bg)
    from PIL import Image
    Image.open(poster).convert("RGB").save(a.out + "_poster.webp", quality=88, method=6)
    print(f"poster: {poster} at t = {times[at]:.0f}")

    tmp = tempfile.mkdtemp(prefix="merger_frames_", dir=os.path.dirname(os.path.abspath(a.out)))
    try:
        for k in range(len(outputs)):
            draw(k)
            fig.savefig(os.path.join(tmp, f"{k:05d}.png"), dpi=100, facecolor=bg)
        pad = f"tpad=stop_mode=clone:stop_duration={a.hold}"
        src = ["ffmpeg", "-y", "-loglevel", "error", "-framerate", str(a.fps), "-i", os.path.join(tmp, "%05d.png"),
               "-vf", pad, "-r", "24", "-an", "-pix_fmt", "yuv420p"]
        subprocess.run(src + ["-c:v", "libx264", "-preset", "slow", "-crf", "23", "-movflags", "+faststart",
                              a.out + ".mp4"], check=True)
        subprocess.run(src + ["-c:v", "libvpx-vp9", "-crf", "36", "-b:v", "0", "-row-mt", "1", a.out + ".webm"],
                       check=True)
    finally:
        shutil.rmtree(tmp)
    for ext in (".mp4", ".webm", "_poster.webp"):
        print(f"{a.out}{ext}: {os.path.getsize(a.out + ext) / 1e6:.2f} MB")
    print(f"{len(outputs)} outputs, t = {times[0]:.0f} to {times[-1]:.0f}, {len(outputs) / a.fps + a.hold:.1f} s")


if __name__ == "__main__":
    main()
