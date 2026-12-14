#!/usr/bin/env python3
"""Render the plane output of a `fields` observer as an animation and a still (roadmap 7h).

    python3 benchmarks/tools/render_fields.py RUN_fields.xmf [--movie OUT.mp4] [--still OUT.png] [--at T]
        [--inner chi] [--inner-extent 8] [--outer psi4_re] [--extent 60] [--mask 8] [--vmax V]
        [--pixels 480] [--fps 20] [--every 1]

RUN_fields.xmf: the XDMF file of a `fields` observer written with `plane = "xy"` (or "xz", "yz"), as in
benchmarks/runs/black_holes/binary_r1_movie.toml. Every output time becomes a frame. Each panel is sampled on a
square of pixels: every refinement box is painted from the coarsest level to the finest, so each pixel shows the
finest level that holds it (points a level leaves as NaN, such as Psi4 near a box's faces, keep the coarser value).

Two panels by default, for a black-hole binary:
  left  (--inner, default chi): a field near the black holes, out to --inner-extent (default 8);
  right (--outer, default psi4_re): out to --extent (default: the whole plane but its outer five points). A Psi4
        field is multiplied by the radius r, so that outgoing waves keep their amplitude as they spread; inside
        --mask (default 8) it is greyed out (the black holes and their near zone, where Psi4 is not radiation). The colour scale is symmetric, fixed for the whole
        film (--vmax, or the 99.5th percentile of |r Psi4| over every tenth frame).
Either panel can be switched off with "none"; any field written by the observer can be chosen (alpha, chi, K, ...).

--movie: MP4 through ffmpeg when it is installed, otherwise an animated GIF or WebP (by the file's extension)
through Pillow. --still: one PNG at the time nearest --at (default: the last output). Without either option the
script writes RUN_fields.mp4 (or .gif) and RUN_fields_still.png beside the XDMF file. --every k uses every k-th
output only. Needs numpy, h5py and matplotlib (and ffmpeg for MP4).
"""
import argparse
import os
import shutil
import xml.etree.ElementTree as ET

import h5py
import matplotlib

matplotlib.use("Agg")
import matplotlib.animation as animation  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

AXES = "xyz"


class Block:
    """One refinement box cut by the plane: level, origin and spacing (x, y, z), points (x, y, z), data items."""

    def __init__(self, grid, folder):
        name = grid.get("Name")
        self.level = int(name[len("level"):].split("_")[0])
        dz, dy, dx = (int(v) for v in grid.find("Topology").get("Dimensions").split())
        self.dims = (dx, dy, dz)
        origin, spacing = grid.find("Geometry").findall("DataItem")
        self.origin = [float(v) for v in origin.text.split()][::-1]
        self.dx = float(spacing.text.split()[0])
        self.items = {a.get("Name"): a.find("DataItem").text.strip() for a in grid.findall("Attribute")}
        self.folder = folder

    def plane(self, field):
        """The field on the plane, indexed [v][u] (u, v the in-plane axes), and the normal axis."""
        file, path = self.items[field].split(":", 1)
        with h5py.File(os.path.join(self.folder, file), "r") as f:
            d = np.asarray(f[path][...], dtype=np.float64)  # [nz][ny][nx]
        normal = self.dims.index(1)
        return np.squeeze(d, axis=2 - normal), normal


def read_xdmf(path):
    """The outputs: a list of (t, blocks)."""
    folder = os.path.dirname(os.path.abspath(path))
    root = ET.parse(path).getroot()
    temporal = root.find("Domain").find("Grid")
    return [(float(o.find("Time").get("Value")), [Block(g, folder) for g in o.findall("Grid")])
            for o in temporal.findall("Grid")]


def composite(blocks, field, extent, pixels):
    """The field on a pixels x pixels square of half-width `extent` about the origin, finest level on top."""
    s = np.linspace(-extent, extent, pixels)
    img = np.full((pixels, pixels), np.nan)
    for b in sorted(blocks, key=lambda b: b.level):
        if field not in b.items:
            continue
        d, normal = b.plane(field)
        u, v = [a for a in range(3) if a != normal]
        iu = np.rint((s - b.origin[u]) / b.dx).astype(int)
        iv = np.rint((s - b.origin[v]) / b.dx).astype(int)
        cu = np.flatnonzero((iu >= 0) & (iu < b.dims[u]))
        cv = np.flatnonzero((iv >= 0) & (iv < b.dims[v]))
        if len(cu) == 0 or len(cv) == 0:
            continue
        vals = d[np.ix_(iv[cv], iu[cu])]
        sub = img[np.ix_(cv, cu)]
        ok = np.isfinite(vals)
        sub[ok] = vals[ok]
        img[np.ix_(cv, cu)] = sub
    return img


def plane_axes(outputs):
    """The names of the in-plane axes (u, v)."""
    flat = [b for b in outputs[0][1] if 1 in b.dims]
    if not flat:
        raise SystemExit("this XDMF file holds volumes, not a plane: write it with plane = \"xy\" (or \"xz\", \"yz\")")
    normal = flat[0].dims.index(1)
    return [AXES[a] for a in range(3) if a != normal]


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("xdmf")
    p.add_argument("--movie")
    p.add_argument("--still")
    p.add_argument("--at", type=float, help="time of the still (default: the last output)")
    p.add_argument("--inner", default="chi")
    p.add_argument("--inner-extent", type=float, default=8.0)
    p.add_argument("--outer", default="psi4_re")
    p.add_argument("--extent", type=float, help="half-width of the outer panel (default: the whole plane)")
    p.add_argument("--mask", type=float, default=8.0)
    p.add_argument("--vmax", type=float)
    p.add_argument("--pixels", type=int, default=480)
    p.add_argument("--fps", type=int, default=20)
    p.add_argument("--every", type=int, default=1)
    a = p.parse_args()

    outputs = read_xdmf(a.xdmf)[:: a.every]
    if not outputs:
        raise SystemExit("no outputs in " + a.xdmf)
    hu, hv = plane_axes(outputs)
    stem = os.path.splitext(a.xdmf)[0]
    if not a.movie and not a.still:
        a.movie = stem + (".mp4" if shutil.which("ffmpeg") else ".gif")
        a.still = stem + "_still.png"
    if a.extent is None:
        coarse = min(outputs[0][1], key=lambda b: b.level)
        u = AXES.index(hu)
        a.extent = (0.5 * (coarse.dims[u] - 1) - 5) * coarse.dx  # Psi4 is NaN within five points of the faces
    panels = [(f, e) for f, e in [(a.inner, a.inner_extent), (a.outer, a.extent)] if f != "none"]
    if not panels:
        raise SystemExit("both panels are switched off")

    s = [np.linspace(-e, e, a.pixels) for _, e in panels]
    radius = [np.hypot(*np.meshgrid(x, x)) for x in s]

    def frame(k):
        """The images of output k, Psi4 scaled by r and masked inside --mask."""
        imgs = []
        for (f, e), r in zip(panels, radius):
            img = composite(outputs[k][1], f, e, a.pixels)
            if f.startswith("psi4") or f == "abs_psi4":
                img = img * r
                img[r < a.mask] = np.nan
            imgs.append(img)
        return imgs

    # fixed colour scales: from every tenth frame
    sample = [frame(k) for k in range(0, len(outputs), max(1, len(outputs) // 10))]
    scales = []
    for i, (f, _) in enumerate(panels):
        vals = np.concatenate([fr[i][np.isfinite(fr[i])] for fr in sample])
        if f.startswith("psi4"):
            v = a.vmax or (np.percentile(np.abs(vals), 99.5) if len(vals) else 1.0)
            scales.append(dict(cmap="RdBu_r", vmin=-v, vmax=v))
        else:
            scales.append(dict(cmap="magma", vmin=np.min(vals), vmax=np.max(vals)))

    fig, axes = plt.subplots(1, len(panels), figsize=(5.2 * len(panels), 5.0), squeeze=False)
    cmap_bad = "#bbbbbb"
    shown = []
    for ax, (f, e), sc in zip(axes[0], panels, scales):
        cmap = plt.get_cmap(sc.pop("cmap")).copy()
        cmap.set_bad(cmap_bad)
        im = ax.imshow(np.zeros((a.pixels, a.pixels)), origin="lower", extent=(-e, e, -e, e), cmap=cmap, **sc)
        label = ("r Re Ψ₄" if f == "psi4_re" else "r Im Ψ₄" if f == "psi4_im" else "r |Ψ₄|" if f == "abs_psi4"
                 else {"chi": "χ", "alpha": "α"}.get(f, f))
        fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04).set_label(label)
        ax.set_xlabel(f"{hu} / M")
        ax.set_ylabel(f"{hv} / M")
        shown.append(im)
    title = fig.suptitle("")
    fig.tight_layout()

    def draw(k):
        for im, img in zip(shown, frame(k)):
            im.set_data(img)
        title.set_text(f"t = {outputs[k][0]:.0f} M")
        return shown + [title]

    if a.still:
        times = np.array([t for t, _ in outputs])
        draw(int(np.argmin(np.abs(times - (times[-1] if a.at is None else a.at)))))
        fig.savefig(a.still, dpi=100)
        print("still:", a.still)
    if a.movie:
        anim = animation.FuncAnimation(fig, draw, frames=len(outputs), blit=False)
        if a.movie.endswith(".mp4"):
            if not animation.writers.is_available("ffmpeg"):
                raise SystemExit("ffmpeg is not installed: write a .gif or .webp instead")
            writer = animation.FFMpegWriter(fps=a.fps, bitrate=4000)
        else:
            writer = animation.PillowWriter(fps=a.fps)
        anim.save(a.movie, writer=writer, dpi=100)
        print(f"movie: {a.movie} ({len(outputs)} frames)")


if __name__ == "__main__":
    main()
