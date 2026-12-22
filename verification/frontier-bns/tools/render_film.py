#!/usr/bin/env python3
"""Visualisation of the magnetised neutron-star merger: density and magnetic field in two planes (Study 5).

    python3 verification/frontier-bns/tools/render_film.py OUT RUNDIR [RUNDIR ...] [--name bns_apr_0000_coarse]
        [--planes 9 10] [--merger 3828] [--extent 30] [--at 4848] [--stills T ...]

RUNDIR: a folder that holds the per-output files of the run's two `fields` observers, NAME_fields_9/NNNNNN.h5 and
NAME_fields_10/NNNNNN.h5 (which plane each holds is read from the files, not from the number). Give several folders
for a run copied in pieces: an output number found in more than one is used once, from the last folder, and the
times must then be evenly spaced and the same in both planes, or the script stops.

Four panels on one fixed scale for the whole visualisation:
  left:   the rest-mass density, g/cm³, logarithmic (inferno);
  right:  the strength of the magnetic field in the fluid's frame, b = √(b²), in gauss, logarithmic (viridis);
  top:    the orbital plane z = 0, seen from above;
  bottom: the meridional plane y = 0, seen from the side (the axis of rotation points up). It stands still while
          the stars orbit, so before the merger they cross it only now and then.
Units: 1 M☉ of length = 1.476625 km, of time = 4.925491e-3 ms; density × 6.175828e17 g/cm³; the code's field is in
Heaviside–Lorentz form, × 8.351966e19 G (mhd::B_UNIT_GAUSS, docs/guide/src/magnetic-fields.md).

Sampling as benchmarks/tools/render_fields.py: bicubic through the computed values, finest refinement box on top. The
interpolation is done on the values' logarithms, so that it cannot turn a steep edge negative. No picture is
interpolated in time: each output is shown as it is, for --hold-* ticks of a 24-a-second visualisation, longer between
--slow-from and --slow-to (ms after the merger). With an output every 0.24 ms the remnant turns by more than a
quarter of a turn between two pictures, so its apparent sense and rate of rotation mean nothing.

Writes OUT.mp4 (H.264, yuv420p, faststart, no audio), OUT.webm (VP9), OUT_poster.png/.webp at time --at. With
--stills it only writes OUT_tNNNNN.png at the outputs nearest the given times.
"""
import argparse
import glob
import os
import shutil
import subprocess
import sys
import tempfile

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..")
sys.path.insert(0, os.path.join(ROOT, "benchmarks", "tools"))
sys.path.insert(0, os.path.join(ROOT, "verification", "neutron-star-merger", "tools"))
import render_fields as rf  # noqa: E402
from render_merger_film import Box  # noqa: E402

import h5py  # noqa: E402
import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.colors as mcolors  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

MS = 4.925490947e-3        # G M☉ / c³ in ms
KM = 1.476625038           # G M☉ / c² in km
G_CM3 = 6.175828e17        # c⁶ / (G³ M☉²) in g/cm³
B_GAUSS = 8.351966458e19   # mhd::B_UNIT_GAUSS
FPS = 24


class LogBox(Box):
    """A box whose values come as log10, for the interpolation."""

    def plane(self, field):
        d, normal = super().plane(field)
        with np.errstate(divide="ignore", invalid="ignore"):
            return np.log10(np.maximum(d, 1e-60)), normal


def outputs_of(dirs, name, number):
    """(plane normal, [(t, boxes)]) of one `fields` observer, each output once."""
    files = {}
    for d in dirs:
        for path in glob.glob(os.path.join(d, f"{name}_fields_{number}", "[0-9]" * 6 + ".h5")):
            files[int(os.path.basename(path)[:6])] = path
    if not files:
        raise SystemExit(f"no {name}_fields_{number}/NNNNNN.h5 in {dirs}")
    out = []
    for _, path in sorted(files.items()):
        with h5py.File(path, "r") as f:
            out.append((float(f.attrs["time"]), [LogBox(path, k, f[k]) for k in f if k.startswith("level")]))
    t = np.array([o[0] for o in out])
    if len(t) > 2 and np.ptp(np.diff(t)) > 1e-6 * np.diff(t)[0]:
        raise SystemExit(f"fields_{number}: the times are not evenly spaced (an output is missing?)")
    return out[0][1][0].dims.index(1), out


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("out")
    p.add_argument("dirs", nargs="+")
    p.add_argument("--name", default="bns_apr_0000_coarse")
    p.add_argument("--planes", type=int, nargs=2, default=[9, 10], help="numbers of the two fields observers")
    p.add_argument("--merger", type=float, default=3828.0, help="time of the merger (code units)")
    p.add_argument("--extent", type=float, default=30.0, help="half-width of every panel (code units)")
    p.add_argument("--rho", type=float, nargs=2, default=[1e8, 1.2e15], help="colour scale, g/cm³")
    p.add_argument("--b", type=float, nargs=2, default=[1e13, 5e16], help="colour scale, gauss")
    p.add_argument("--at", type=float, default=4848.0, help="time of the poster")
    p.add_argument("--stills", type=float, nargs="+")
    p.add_argument("--width", type=int, default=960, help="pixels")
    p.add_argument("--hold-before", type=int, default=2, help="ticks of 1/24 s each output is shown")
    p.add_argument("--hold-slow", type=int, default=8)
    p.add_argument("--hold-after", type=int, default=3)
    p.add_argument("--slow-from", type=float, default=-1.5)
    p.add_argument("--slow-to", type=float, default=3.0)
    p.add_argument("--hold-end", type=float, default=2.0, help="seconds the last picture is held")
    p.add_argument("--threads", type=int, default=4)
    a = p.parse_args()

    planes = dict(outputs_of(a.dirs, a.name, k) for k in a.planes)
    if set(planes) != {1, 2}:
        raise SystemExit("need one plane z = 0 and one plane y = 0")
    top, side = planes[2], planes[1]
    times = np.array([t for t, _ in top])
    if not np.array_equal(times, [t for t, _ in side]):
        raise SystemExit("the two planes were not written at the same times")
    ms = (times - a.merger) * MS

    w = a.width
    h = int(round(w * 1.18 / 2)) * 2
    e = a.extent * KM
    bg, fg = "#0a0b10", "#e3e6ec"
    fig = plt.figure(figsize=(w / 100, h / 100), facecolor=bg)
    pw, ph = 0.485, 0.485 * w / h
    n = int(round(pw * w))
    x0, y0 = [0.01, 0.505], [0.078 + ph + 0.01, 0.078]
    cmaps = []
    for name in ("inferno", "viridis"):
        c = plt.get_cmap(name).copy()
        c.set_bad(bg)
        cmaps.append(c)
    norms = [mcolors.LogNorm(*a.rho), mcolors.LogNorm(*a.b)]
    ims = {}
    for i in range(2):
        for j in range(2):
            ax = fig.add_axes([x0[j], y0[i], pw, ph])
            ax.set_axis_off()
            ims[i, j] = ax.imshow(np.full((n, n), norms[j].vmin), origin="lower", extent=(-e, e, -e, e),
                                  cmap=cmaps[j], norm=norms[j], interpolation="nearest")
            if j == 0:
                ax.text(-0.96 * e, 0.95 * e, ["slice from above", "slice from the side"][i], color="white", fontsize=19,
                        ha="left", va="top")
            if i == 1 and j == 0:
                ax.plot([0.94 * e - 20, 0.94 * e], [-0.92 * e] * 2, color="white", lw=2.5, solid_capstyle="butt")
                ax.text(0.94 * e - 10, -0.89 * e, "20 km", color="white", fontsize=19, ha="center", va="bottom")
    clock = fig.text(0.5, 0.988, "", color=fg, fontsize=23, ha="center", va="top")
    for j, (label, ticks, names) in enumerate([
            ("density (g/cm³)", [1e8, 1e10, 1e12, 1e14], ["10⁸", "10¹⁰", "10¹²", "10¹⁴"]),
            ("magnetic field (gauss)", [1e13, 1e14, 1e15, 1e16], ["10¹³", "10¹⁴", "10¹⁵", "10¹⁶"])]):
        fig.text(x0[j] + pw / 2, y0[0] + ph + 0.006, label, color=fg, fontsize=20, ha="center", va="bottom")
        cax = fig.add_axes([x0[j] + 0.02, 0.052, pw - 0.04, 0.016])
        cb = fig.colorbar(ims[0, j], cax=cax, orientation="horizontal")
        cb.outline.set_visible(False)
        cb.minorticks_off()
        cb.set_ticks([t for t in ticks if norms[j].vmin <= t <= norms[j].vmax],
                     labels=[s for t, s in zip(ticks, names) if norms[j].vmin <= t <= norms[j].vmax])
        cax.tick_params(colors=fg, labelsize=17, length=0, pad=4)
        labs = cax.get_xticklabels()
        labs[0].set_ha("left")

    def draw(k):
        for i, plane in enumerate((top, side)):
            boxes = plane[k][1]
            rho = 10 ** rf.composite(boxes, "rho", a.extent, n) * G_CM3
            b = 10 ** (0.5 * rf.composite(boxes, "b2", a.extent, n)) * B_GAUSS
            ims[i, 0].set_data(np.clip(rho, a.rho[0], None))
            ims[i, 1].set_data(np.clip(b, a.b[0], None))
        m = ms[k]
        clock.set_text(f"{abs(m):.1f} ms {'before' if m < 0 else 'after'} the merger")

    if a.stills:
        for t in a.stills:
            k = int(np.argmin(np.abs(times - t)))
            draw(k)
            fig.savefig(f"{a.out}_t{times[k]:05.0f}.png", dpi=100, facecolor=bg)
        return

    draw(int(np.argmin(np.abs(times - a.at))))
    poster = a.out + "_poster.png"
    fig.savefig(poster, dpi=100, facecolor=bg)
    from PIL import Image
    Image.open(poster).convert("RGB").save(a.out + "_poster.webp", quality=85, method=6)

    tmp = tempfile.mkdtemp(prefix="film_frames_", dir=os.path.dirname(os.path.abspath(a.out)))
    try:
        tick = 0
        for k in range(len(times)):
            draw(k)
            first = os.path.join(tmp, f"{tick:05d}.png")
            fig.savefig(first, dpi=100, facecolor=bg)
            hold = a.hold_before if ms[k] < a.slow_from else a.hold_slow if ms[k] <= a.slow_to else a.hold_after
            if k == len(times) - 1:
                hold = int(round(a.hold_end * FPS))
            for i in range(1, hold):
                os.link(first, os.path.join(tmp, f"{tick + i:05d}.png"))
            tick += hold
        src = ["ffmpeg", "-y", "-loglevel", "error", "-framerate", str(FPS), "-i", os.path.join(tmp, "%05d.png"),
               "-an", "-pix_fmt", "yuv420p", "-threads", str(a.threads)]
        subprocess.run(src + ["-c:v", "libx264", "-preset", "slow", "-crf", "25", "-movflags", "+faststart",
                              a.out + ".mp4"], check=True)
        subprocess.run(src + ["-c:v", "libvpx-vp9", "-crf", "38", "-b:v", "0", "-row-mt", "1", a.out + ".webm"],
                       check=True)
    finally:
        shutil.rmtree(tmp)
    for ext in (".mp4", ".webm", "_poster.webp"):
        print(f"{a.out}{ext}: {os.path.getsize(a.out + ext) / 1e6:.2f} MB")
    print(f"{len(times)} outputs, {ms[0]:.2f} to {ms[-1]:.2f} ms from the merger, {tick / FPS:.1f} s")


if __name__ == "__main__":
    main()
