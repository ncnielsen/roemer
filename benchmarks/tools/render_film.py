#!/usr/bin/env python3
"""Render the plane output of a `fields` observer as a visualisation of one or more panels (D40: the visualisations of the
Independent Verification pages: scalar hair on a spinning black hole, a Proca star, a boson star).

    python3 benchmarks/tools/render_film.py RUN_fields.xmf --panel FIELD[:EXTENT[:sym]] [--panel ...]
        [--movie OUT.mp4] [--still OUT.png] [--at T] [--start T0] [--end T1] [--title TEXT] [--pixels 480]
        [--fps 20] [--every 1] [--blend 4]

Each --panel shows one field written by the observer (phi_re, abs_phi, alpha, phi, ...) on a square of half-width
EXTENT about the origin (default: the coarsest box), sampled as benchmarks/tools/render_fields.py samples (the
same bicubic interpolant of every box through its own points, the finer level on top, no smoothing). The colour
scale of a panel is fixed for the whole visualisation, from every tenth frame: symmetric about zero with ":sym" (a field
that changes sign, e.g. the real part of a rotating field, in red and blue), otherwise from its least to its largest
value. Points without a value (an excised black hole) are grey. The time label has one decimal.

--movie: MP4 through ffmpeg when it is installed, otherwise an animated GIF or WebP (by the file's extension).
--still: one PNG at the time nearest --at (default: the last output). Without either option the script writes
RUN_fields.mp4 (or .gif) and RUN_fields_still.png beside the XDMF file. --symbol Φ labels a Proca star's scalar
potential (the observer's phi_re, phi_im, abs_phi) as Re Φ, Im Φ, |Φ|.

Needs numpy, h5py and matplotlib (ffmpeg for MP4).
"""
import argparse
import os
import shutil
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from render_fields import AXES, composite, plane_axes, read_xdmf, save_movie  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

LABELS = {"phi_re": "Re φ", "phi_im": "Im φ", "abs_phi": "|φ|", "alpha": "α", "chi": "χ", "phi": "φ"}


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("xdmf")
    p.add_argument("--panel", action="append", required=True, help="FIELD[:EXTENT[:sym]]")
    p.add_argument("--movie")
    p.add_argument("--still")
    p.add_argument("--at", type=float)
    p.add_argument("--start", type=float)
    p.add_argument("--end", type=float)
    p.add_argument("--title", default="")
    p.add_argument("--symbol", default="φ", help="the symbol of the matter field in the labels (Φ for a Proca star)")
    p.add_argument("--pixels", type=int, default=480)
    p.add_argument("--fps", type=int, default=20)
    p.add_argument("--every", type=int, default=1)
    p.add_argument("--blend", type=float, default=4.0)
    a = p.parse_args()

    outputs = [(t, bl) for t, bl in read_xdmf(a.xdmf)[:: a.every]
               if (a.start is None or t >= a.start - 1e-9) and (a.end is None or t <= a.end + 1e-9)]
    if not outputs:
        raise SystemExit("no outputs in " + a.xdmf + " between --start and --end")
    times = np.array([t for t, _ in outputs])
    hu, hv = plane_axes(outputs)
    stem = os.path.splitext(a.xdmf)[0]
    if not a.movie and not a.still:
        a.movie = stem + (".mp4" if shutil.which("ffmpeg") else ".gif")
        a.still = stem + "_still.png"
    coarse = min(outputs[0][1], key=lambda b: b.level)
    whole = 0.5 * (coarse.dims[AXES.index(hu)] - 1) * coarse.dx

    panels = []
    for spec in a.panel:
        parts = spec.split(":")
        field = parts[0]
        if not any(field in b.items for b in outputs[0][1]):
            raise SystemExit(f"the observer did not write '{field}' (it wrote {sorted(outputs[0][1][0].items)})")
        extent = float(parts[1]) if len(parts) > 1 and parts[1] else whole
        panels.append((field, extent, len(parts) > 2 and parts[2] == "sym"))

    def image(k, f, e):
        return composite(outputs[k][1], f, e, a.pixels, a.blend)

    def scale(f, e, sym):
        vals = np.concatenate([im[np.isfinite(im)] for im in
                               (image(k, f, e) for k in range(0, len(outputs), max(1, len(outputs) // 10)))])
        if not len(vals):
            return dict(vmin=-1.0, vmax=1.0)
        if sym:
            v = np.max(np.abs(vals)) or 1.0
            return dict(vmin=-v, vmax=v)
        lo, hi = np.min(vals), np.max(vals)
        return dict(vmin=lo, vmax=hi if hi > lo else lo + 1.0)

    fig, axes = plt.subplots(1, len(panels), figsize=(5.2 * len(panels), 5.0), squeeze=False)
    shown = []
    for ax, (f, e, sym) in zip(axes[0], panels):
        cmap = plt.get_cmap("RdBu_r" if sym else "magma").copy()
        cmap.set_bad("#bbbbbb")
        im = ax.imshow(np.zeros((a.pixels, a.pixels)), origin="lower", extent=(-e, e, -e, e), cmap=cmap,
                       interpolation="nearest", **scale(f, e, sym))
        fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04).set_label(LABELS.get(f, f).replace("φ", a.symbol))
        ax.set_xlabel(f"{hu} / M")
        ax.set_ylabel(f"{hv} / M")
        shown.append(im)
    title = fig.suptitle("")
    fig.tight_layout()

    def draw(k):
        for im, (f, e, _) in zip(shown, panels):
            im.set_data(image(k, f, e))
        title.set_text(f"{a.title}{'   ' if a.title else ''}t = {outputs[k][0]:.1f} M")
        return shown + [title]

    if a.still:
        k = int(np.argmin(np.abs(times - (times[-1] if a.at is None else a.at))))
        draw(k)
        fig.savefig(a.still, dpi=100)
        print("still:", a.still)
    if a.movie:
        save_movie(fig, draw, len(outputs), a.movie, a.fps)


if __name__ == "__main__":
    main()
