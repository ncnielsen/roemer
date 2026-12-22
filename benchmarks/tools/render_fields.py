#!/usr/bin/env python3
"""Render the plane output of a `fields` observer as an animation and a still (roadmap 7h).

    python3 benchmarks/tools/render_fields.py RUN_fields.xmf [--movie OUT.mp4] [--still OUT.png] [--at T]
        [--start T0] [--end T1] [--inner chi] [--inner-extent 8] [--outer psi4_re] [--extent 60] [--mask 8]
        [--vmax V] [--pixels 480] [--fps 20] [--every 1] [--blend 4] [--smooth 0]
    python3 benchmarks/tools/render_fields.py RUN_fields.xmf --web OUT [--start 120] [--end T1] [--at 225]
        [--vmax 0.035] [--pixels 900] [--inner-extent 6] [--smooth 0.8] [--light]

RUN_fields.xmf: the XDMF file of a `fields` observer written with `plane = "xy"` (or "xz", "yz"), as in
verification/orbiting-binary/runs/binary_r1_movie.toml. Every output time from --start to --end (default: all) becomes
a frame.

Sampling. Each panel is a square of pixels. Every refinement box is interpolated to the pixels with a bicubic
(Catmull-Rom) interpolant through its own grid points (no smoothing: the image passes through the computed
values), and the boxes are painted from the coarsest level to the finest. A finer box takes over from the
coarser one gradually, over --blend of its points (default 4) inside the edge of the region where it holds
values (Psi4 is NaN within five points of a box face), so the change of level shows no seam: in that band the
picture is a weighted mean of two computed values of the same field. --smooth s (in M) then applies a Gaussian
of width s to r Psi4, for display only: it damps the grid-scale noise of the field (features a few points of the
finer levels across) and leaves the waves, ten and more M long, nearly untouched (s = 0.8 keeps about 90% of the
amplitude of the ringdown, wavelength about 12 M).

Two panels by default, for a black-hole binary:
  left  (--inner, default chi): a field near the black holes, out to --inner-extent (default 8);
  right (--outer, default psi4_re): out to --extent (default: the whole plane but its outer five points). A Psi4
        field is multiplied by the radius r, so that outgoing waves keep their amplitude as they spread; inside
        --mask (default 8) it is greyed out (the black holes and their near zone, where Psi4 is not radiation).
        The colour scale is symmetric, fixed for the whole visualisation (--vmax, or the 99.5th percentile of |r Psi4|
        over every tenth frame). Values beyond it saturate.
Either panel can be switched off with "none"; any field written by the observer can be chosen (alpha, chi, K, ...).

The junk radiation of the initial data crosses the region shown and has left it by t = extent + 30 or so (R1,
extent 70: t = 100); --start skips it, and the time label says where the visualisation starts.

--movie: MP4 through ffmpeg when it is installed, otherwise an animated GIF or WebP (by the file's extension)
through Pillow. --still: one PNG at the time nearest --at (default: the last output). Without either option the
script writes RUN_fields.mp4 (or .gif) and RUN_fields_still.png beside the XDMF file. --every k uses every k-th
output only.

--web OUT: the version for a web page instead: one square panel of r Re Psi4 (dark background, or white with
--light; linear colour scale +-vmax, default 0.035, which the merger waves fill), the black holes as a disc of chi
in the top right corner (radius --inner-extent, default 6), a 20 M scale bar and a small "t = ... M" label, no
title (the page gives the caption). It writes OUT.mp4 (H.264, yuv420p, faststart, no audio), OUT.webm (VP9) when
ffmpeg has libvpx-vp9, and a poster OUT_poster.png and OUT_poster.webp at --at (default 225). Defaults for --web:
--start 120 (the late inspiral, after the junk radiation), --pixels 900, --smooth 0.8. The wave field fades
to the background over the last half second, so that the visualisation loops without a jump.

Needs numpy, h5py and matplotlib (ffmpeg for MP4 and WebM, Pillow for the WebP poster).
"""
import argparse
import os
import shutil
import subprocess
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


def cubic_weights(s, origin, dx, n):
    """Catmull-Rom weights W (len(s) x n) taking n grid values on a line to the positions s, and the positions
    in grid points. Rows outside the grid are zero; at its ends the stencil repeats the end value."""
    f = (s - origin) / dx
    i = np.floor(f).astype(int)
    t = f - i
    rows = np.flatnonzero((f >= 0) & (f <= n - 1))
    W = np.zeros((len(s), n))
    for k, w in enumerate([((-t + 2) * t - 1) * t / 2, ((3 * t - 5) * t * t + 2) / 2,
                           ((-3 * t + 4) * t + 1) * t / 2, (t - 1) * t * t / 2]):
        np.add.at(W, (rows, np.clip(i[rows] + k - 1, 0, n - 1)), w[rows])
    return W, f


def composite(blocks, field, extent, pixels, blend=4.0):
    """The field on a pixels x pixels square of half-width `extent` about the origin, finest level on top: each
    box is interpolated bicubically and fades in over `blend` of its points inside the edge of its values."""
    s = np.linspace(-extent, extent, pixels)
    img = np.full((pixels, pixels), np.nan)
    for b in sorted(blocks, key=lambda b: b.level):
        if field not in b.items:
            continue
        d, normal = b.plane(field)
        u, v = [a for a in range(3) if a != normal]
        ok = np.isfinite(d)
        if not ok.any():
            continue
        rows, cols = np.flatnonzero(ok.any(1)), np.flatnonzero(ok.any(0))  # the rectangle that holds values
        d, ok = d[rows[0]:rows[-1] + 1, cols[0]:cols[-1] + 1], ok[rows[0]:rows[-1] + 1, cols[0]:cols[-1] + 1]
        Wu, fu = cubic_weights(s, b.origin[u] + cols[0] * b.dx, b.dx, d.shape[1])
        Wv, fv = cubic_weights(s, b.origin[v] + rows[0] * b.dx, b.dx, d.shape[0])
        if not (Wu.any() and Wv.any()):
            continue
        val = Wv @ np.where(ok, d, 0.0) @ Wu.T
        edge = np.minimum.outer(np.minimum(fv, d.shape[0] - 1 - fv), np.minimum(fu, d.shape[1] - 1 - fu))
        w = np.clip(edge / blend, 0, 1) if blend > 0 else (edge >= 0).astype(float)
        w = np.where(np.isfinite(img), w, edge >= 0)  # nothing coarser below: no fade
        w[(np.abs(Wv) @ (~ok) @ np.abs(Wu).T) > 0] = 0  # the stencil reaches a NaN inside the rectangle
        under = np.where(np.isfinite(img), img, val)
        img = np.where(w > 0, w * val + (1 - w) * under, img)
    return img


def smooth(img, extent, sigma):
    """A Gaussian of width sigma (in M) over the finite values of img (a normalised convolution: NaNs stay NaN
    and do not spread). Used for display only, to damp grid-scale noise far below the wavelengths of the waves."""
    s = np.linspace(-extent, extent, img.shape[0])
    G = np.exp(-0.5 * ((s[:, None] - s[None, :]) / sigma) ** 2)
    ok = np.isfinite(img)
    out = (G @ np.where(ok, img, 0.0) @ G.T) / (G @ ok @ G.T)
    return np.where(ok, out, np.nan)


def plane_axes(outputs):
    """The names of the in-plane axes (u, v)."""
    flat = [b for b in outputs[0][1] if 1 in b.dims]
    if not flat:
        raise SystemExit("this XDMF file holds volumes, not a plane: write it with plane = \"xy\" (or \"xz\", \"yz\")")
    normal = flat[0].dims.index(1)
    return [AXES[a] for a in range(3) if a != normal]


def label_of(f):
    return ("r Re Ψ₄" if f == "psi4_re" else "r Im Ψ₄" if f == "psi4_im" else "r |Ψ₄|" if f == "abs_psi4"
            else {"chi": "χ", "alpha": "α"}.get(f, f))


def save_movie(fig, draw, n, path, fps):
    """Write the n frames drawn by draw(k) to path: MP4 (H.264) or WebM (VP9) through ffmpeg, else GIF/WebP."""
    anim = animation.FuncAnimation(fig, draw, frames=n, blit=False)
    if path.endswith((".mp4", ".webm")):
        if not animation.writers.is_available("ffmpeg"):
            raise SystemExit("ffmpeg is not installed: write a .gif or .webp instead")
        if path.endswith(".mp4"):
            writer = animation.FFMpegWriter(fps=fps, codec="libx264", extra_args=[
                "-preset", "slow", "-crf", "21", "-pix_fmt", "yuv420p", "-movflags", "+faststart", "-an"])
        else:
            writer = animation.FFMpegWriter(fps=fps, codec="libvpx-vp9", extra_args=[
                "-crf", "33", "-b:v", "0", "-pix_fmt", "yuv420p", "-row-mt", "1", "-an"])
    else:
        writer = animation.PillowWriter(fps=fps)
    anim.save(path, writer=writer, dpi=100, savefig_kwargs={"facecolor": fig.get_facecolor()})
    print(f"movie: {path} ({n} frames, {os.path.getsize(path) / 1e6:.1f} MB)")


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("xdmf")
    p.add_argument("--movie")
    p.add_argument("--still")
    p.add_argument("--web", metavar="OUT", help="write OUT.mp4, OUT.webm and OUT_poster.png/.webp for a web page")
    p.add_argument("--at", type=float, help="time of the still (default: the last output; 225 for --web)")
    p.add_argument("--start", type=float, help="first time shown (default: the first output; 120 for --web)")
    p.add_argument("--end", type=float, help="last time shown (default: the last output)")
    p.add_argument("--inner", default="chi")
    p.add_argument("--inner-extent", type=float, help="half-width of the inner panel (default 8; 6 for --web)")
    p.add_argument("--outer", default="psi4_re")
    p.add_argument("--extent", type=float, help="half-width of the outer panel (default: the whole plane)")
    p.add_argument("--mask", type=float, default=8.0)
    p.add_argument("--vmax", type=float, help="colour scale of r Psi4 (default: from the data; 0.035 for --web)")
    p.add_argument("--blend", type=float, default=4.0, help="points over which a finer level fades in")
    p.add_argument("--smooth", type=float, help="Gaussian width (M) on r Psi4, display only (default 0; 0.8 for --web)")
    p.add_argument("--light", action="store_true", help="--web on a white background")
    p.add_argument("--pixels", type=int, help="pixels across a panel (default 480; 900 for --web)")
    p.add_argument("--fps", type=int, default=20)
    p.add_argument("--every", type=int, default=1)
    a = p.parse_args()
    if a.web:
        a.start = 120.0 if a.start is None else a.start
        a.vmax = a.vmax or 0.035
        a.at = 225.0 if a.at is None else a.at
        a.pixels = a.pixels or 900
        a.inner_extent = 6.0 if a.inner_extent is None else a.inner_extent
        a.smooth = 0.8 if a.smooth is None else a.smooth
    a.inner_extent = 8.0 if a.inner_extent is None else a.inner_extent
    a.pixels = a.pixels or 480

    outputs = [(t, bl) for t, bl in read_xdmf(a.xdmf)[:: a.every]
               if (a.start is None or t >= a.start - 1e-9) and (a.end is None or t <= a.end + 1e-9)]
    if not outputs:
        raise SystemExit("no outputs in " + a.xdmf + " between --start and --end")
    times = np.array([t for t, _ in outputs])
    hu, hv = plane_axes(outputs)
    stem = os.path.splitext(a.xdmf)[0]
    if not a.movie and not a.still and not a.web:
        a.movie = stem + (".mp4" if shutil.which("ffmpeg") else ".gif")
        a.still = stem + "_still.png"
    if a.extent is None:
        coarse = min(outputs[0][1], key=lambda b: b.level)
        u = AXES.index(hu)
        a.extent = (0.5 * (coarse.dims[u] - 1) - 5) * coarse.dx  # Psi4 is NaN within five points of the faces
    panels = [(f, e) for f, e in [(a.inner, a.inner_extent), (a.outer, a.extent)] if f != "none"]
    if not panels:
        raise SystemExit("both panels are switched off")

    def image(k, f, e, pixels):
        """Field f of output k on the square of half-width e; Psi4 scaled by r and masked inside --mask."""
        img = composite(outputs[k][1], f, e, pixels, a.blend)
        if f.startswith("psi4") or f == "abs_psi4":
            x = np.linspace(-e, e, pixels)
            r = np.hypot(*np.meshgrid(x, x))
            img = img * r
            img[r < a.mask] = np.nan
            if a.smooth:
                img = smooth(img, e, a.smooth)
        return img

    def scale(f, e, pixels):
        """The colour map and fixed range of field f, from every tenth frame (Psi4: symmetric, or --vmax)."""
        if f.startswith("psi4") and a.vmax:
            return dict(vmin=-a.vmax, vmax=a.vmax)
        vals = np.concatenate([im[np.isfinite(im)] for im in
                               (image(k, f, e, pixels) for k in range(0, len(outputs), max(1, len(outputs) // 10)))])
        if f.startswith("psi4"):
            v = np.percentile(np.abs(vals), 99.5) if len(vals) else 1.0
            return dict(vmin=-v, vmax=v)
        return dict(vmin=np.min(vals), vmax=np.max(vals))

    def nearest(t):
        return int(np.argmin(np.abs(times - (times[-1] if t is None else t))))

    if a.web:
        web(a, outputs, image, scale, nearest)
        return

    fig, axes = plt.subplots(1, len(panels), figsize=(5.2 * len(panels), 5.0), squeeze=False)
    shown = []
    for ax, (f, e) in zip(axes[0], panels):
        cmap = plt.get_cmap("RdBu_r" if f.startswith("psi4") else "magma").copy()
        cmap.set_bad("#bbbbbb")
        im = ax.imshow(np.zeros((a.pixels, a.pixels)), origin="lower", extent=(-e, e, -e, e), cmap=cmap,
                       interpolation="nearest", **scale(f, e, a.pixels))
        fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04).set_label(label_of(f))
        ax.set_xlabel(f"{hu} / M")
        ax.set_ylabel(f"{hv} / M")
        shown.append(im)
    title = fig.suptitle("")
    fig.tight_layout()

    def draw(k):
        for im, (f, e) in zip(shown, panels):
            im.set_data(image(k, f, e, a.pixels))
        title.set_text(f"t = {outputs[k][0]:.0f} M")
        return shown + [title]

    if a.still:
        draw(nearest(a.at))
        fig.savefig(a.still, dpi=100)
        print("still:", a.still)
    if a.movie:
        save_movie(fig, draw, len(outputs), a.movie, a.fps)


def web(a, outputs, image, scale, nearest):
    """One square panel of r Psi4 with a chi inset, a scale bar and a time label; movie, WebM and poster."""
    if a.light:
        bg, fg, waves = "#ffffff", "#333333", "RdBu_r"
    else:
        bg, fg, waves = "#0a0b10", "#c8ccd4", "berlin" if "berlin" in plt.colormaps() else "RdBu_r"
    n, e, ie = a.pixels, a.extent, a.inner_extent
    fig = plt.figure(figsize=(n / 100, n / 100), facecolor=bg)
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_axis_off()
    cmap = plt.get_cmap(waves).copy()
    cmap.set_bad(bg)
    wave = ax.imshow(np.zeros((n, n)), origin="lower", extent=(-e, e, -e, e), cmap=cmap, interpolation="nearest",
                     **scale(a.outer, e, n))
    ax.add_patch(plt.Circle((0, 0), a.mask, fill=False, lw=0.6, color=fg, alpha=0.35))
    # inset: chi near the black holes, a disc in the top right corner
    m = int(0.24 * n)
    ins = fig.add_axes([0.75, 0.75, 0.24, 0.24])
    ins.set_axis_off()
    ins.set_xlim(-1.03 * ie, 1.03 * ie)
    ins.set_ylim(-1.03 * ie, 1.03 * ie)
    hole = ins.imshow(np.zeros((m, m)), origin="lower", extent=(-ie, ie, -ie, ie), cmap="magma", vmin=0, vmax=0.9,
                      interpolation="nearest")
    rim = plt.Circle((0, 0), ie, fill=False, lw=0.8, color=fg, alpha=0.6)
    ins.add_patch(rim)
    hole.set_clip_path(rim)
    ins.text(0, -ie * 1.08, f"χ, {2 * ie:.0f} M across", color=fg, fontsize=7, ha="center", va="top", alpha=0.85)
    # scale bar and time
    bar = 20.0
    x0, y0 = e - 0.06 * 2 * e - bar, -e + 0.05 * 2 * e
    ax.plot([x0, x0 + bar], [y0, y0], color=fg, lw=1.2, alpha=0.8, solid_capstyle="butt")
    ax.text(x0 + bar / 2, y0 + 0.012 * 2 * e, f"{bar:.0f} M", color=fg, fontsize=8, ha="center", va="bottom",
            alpha=0.8)
    clock = ax.text(-e + 0.04 * 2 * e, -e + 0.05 * 2 * e, "", color=fg, fontsize=9, va="center", alpha=0.9)
    ax.set_xlim(-e, e)
    ax.set_ylim(-e, e)

    def draw(k):
        wave.set_data(image(k, a.outer, e, n))
        wave.set_alpha(min(1.0, (len(outputs) - 1 - k) / max(1, a.fps // 2)) if k != at else 1.0)  # fade out
        hole.set_data(image(k, a.inner, ie, m))
        clock.set_text(f"t = {outputs[k][0]:.0f} M")
        return [wave, hole, clock]

    at = nearest(a.at)
    draw(at)
    poster = a.web + "_poster.png"
    fig.savefig(poster, dpi=100, facecolor=bg)
    print(f"poster: {poster} ({os.path.getsize(poster) / 1e3:.0f} kB)")
    try:
        from PIL import Image
        Image.open(poster).convert("RGB").save(a.web + "_poster.webp", quality=90, method=6)
        print(f"poster: {a.web}_poster.webp ({os.path.getsize(a.web + '_poster.webp') / 1e3:.0f} kB)")
    except ImportError:
        pass
    save_movie(fig, draw, len(outputs), a.web + ".mp4", a.fps)
    vp9 = subprocess.run(["ffmpeg", "-hide_banner", "-encoders"], capture_output=True, text=True).stdout
    if "libvpx-vp9" in vp9:
        save_movie(fig, draw, len(outputs), a.web + ".webm", a.fps)


if __name__ == "__main__":
    main()
