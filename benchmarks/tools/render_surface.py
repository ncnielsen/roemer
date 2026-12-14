#!/usr/bin/env python3
"""The gravitational waves of a black-hole binary as a 3D height surface over the orbital plane (for a web page).

    python3 benchmarks/tools/render_surface.py RUN_fields.xmf RUN.h5 OUT [--start 90] [--end 250] [--at 195]
        [--extent 60] [--mask 8] [--vmax 0.035] [--height 3.5] [--smooth 1.0] [--width 960] [--fps 18] [--spin 50]

RUN_fields.xmf: the plane output (z = 0) of a `fields` observer, as written by
benchmarks/runs/black_holes/binary_r1_movie.toml; RUN.h5: the same run's results (its 'track' series and its
'horizon' series). Writes OUT.mp4 (H.264, yuv420p, faststart), OUT.webm (VP9, when ffmpeg has libvpx-vp9) and a
poster OUT_poster.webp (and .png) at --at.

The picture. The orbital plane out to r = --extent is drawn as a surface whose height and colour are r Re Psi4,
the gravitational-wave signal times the distance (so outgoing waves keep their amplitude as they spread), on a
fixed scale: --vmax (default 0.035) is drawn --height M high (default 3.5) and is the end of the colour scale.
Every refinement box is interpolated bicubically through its own grid points and the boxes are painted coarsest
to finest, as in render_fields.py (copied here); --smooth s (M) then applies a Gaussian of width s, for display
only (it damps grid-scale noise and keeps about 87% of the ringdown's amplitude, wavelength about 12 M, at the
default s = 1). The faint bumpy texture that remains, a few M across and about a tenth of --vmax, is in the data:
numerical noise of the run (refinement boundaries, the coarse outer levels), not waves; the inspiral waves before
the merger are only a little stronger. Inside r = --mask
the surface is flat (Psi4 there is not radiation); between --mask and --mask + 4 the height is brought in from
zero by a smooth step, a window, not data. The black holes are dark spheres at the puncture positions ('track')
with the mean coordinate radius of their apparent horizons (about 0.45 M: small dots at this scale); from the
first common horizon on (t = 162 for R1), one sphere with its radius. The run finds the horizon of puncture 1 only (the binary is equal-mass and
symmetric), so both holes are drawn with that radius. The camera turns slowly (--spin degrees over the film).

The honest caveat: the height is the wave signal r Re Psi4 (one polarisation, in the simulation's coordinates),
not a shape of space. Space is not a rubber sheet with this shape; the surface is a graph of a number.

The junk radiation of the initial data has left r < 60 by t = 70-80; the film starts at t = 90 (late inspiral)
and runs through the merger (t = 160) and the ringdown to the end of the run. It fades in and out over half a second, so
that it loops.

Needs numpy, h5py, pyvista (offscreen VTK), matplotlib (colour maps), Pillow and ffmpeg.
"""
import argparse
import os
import shutil
import subprocess
import tempfile
import xml.etree.ElementTree as ET

import h5py
import matplotlib
import numpy as np
import pyvista as pv
from scipy.ndimage import map_coordinates

BG = "#0a0b10"


class Block:
    """One refinement box cut by the plane z = 0: level, origin (x, y), spacing, points (x, y), data items."""

    def __init__(self, grid, folder):
        self.level = int(grid.get("Name")[len("level"):].split("_")[0])
        dz, dy, dx = (int(v) for v in grid.find("Topology").get("Dimensions").split())
        assert dz == 1, "needs the plane z = 0 (plane = \"xy\")"
        origin, spacing = grid.find("Geometry").findall("DataItem")
        self.origin = [float(v) for v in origin.text.split()][::-1]
        self.dx = float(spacing.text.split()[0])
        self.items = {a.get("Name"): a.find("DataItem").text.strip() for a in grid.findall("Attribute")}
        self.folder = folder

    def plane(self, field):
        file, path = self.items[field].split(":", 1)
        with h5py.File(os.path.join(self.folder, file), "r") as f:
            return np.asarray(f[path][0], dtype=np.float64)  # [y][x]


def read_xdmf(path):
    """The outputs: a list of (t, blocks)."""
    folder = os.path.dirname(os.path.abspath(path))
    temporal = ET.parse(path).getroot().find("Domain").find("Grid")
    return [(float(o.find("Time").get("Value")), [Block(g, folder) for g in o.findall("Grid")])
            for o in temporal.findall("Grid")]


def cubic_weights(s, origin, dx, n):
    """Catmull-Rom weights (len(s) x n) from n grid values on a line to positions s, and s in grid points."""
    f = (s - origin) / dx
    i = np.floor(f).astype(int)
    t = f - i
    rows = np.flatnonzero((f >= 0) & (f <= n - 1))
    W = np.zeros((len(s), n))
    for k, w in enumerate([((-t + 2) * t - 1) * t / 2, ((3 * t - 5) * t * t + 2) / 2,
                           ((-3 * t + 4) * t + 1) * t / 2, (t - 1) * t * t / 2]):
        np.add.at(W, (rows, np.clip(i[rows] + k - 1, 0, n - 1)), w[rows])
    return W, f


def composite(blocks, field, s, blend=4.0):
    """The field on the square grid s x s, finest level on top, each box fading in over `blend` of its points
    inside the edge of its values (copied from render_fields.py)."""
    img = np.full((len(s), len(s)), np.nan)
    for b in sorted(blocks, key=lambda b: b.level):
        d = b.plane(field)
        ok = np.isfinite(d)
        if not ok.any():
            continue
        rows, cols = np.flatnonzero(ok.any(1)), np.flatnonzero(ok.any(0))
        d, ok = d[rows[0]:rows[-1] + 1, cols[0]:cols[-1] + 1], ok[rows[0]:rows[-1] + 1, cols[0]:cols[-1] + 1]
        Wu, fu = cubic_weights(s, b.origin[0] + cols[0] * b.dx, b.dx, d.shape[1])
        Wv, fv = cubic_weights(s, b.origin[1] + rows[0] * b.dx, b.dx, d.shape[0])
        if not (Wu.any() and Wv.any()):
            continue
        val = Wv @ np.where(ok, d, 0.0) @ Wu.T
        edge = np.minimum.outer(np.minimum(fv, d.shape[0] - 1 - fv), np.minimum(fu, d.shape[1] - 1 - fu))
        w = np.clip(edge / blend, 0, 1)
        w = np.where(np.isfinite(img), w, edge >= 0)
        w[(np.abs(Wv) @ (~ok) @ np.abs(Wu).T) > 0] = 0
        img = np.where(w > 0, w * val + (1 - w) * np.where(np.isfinite(img), img, val), img)
    return img


def smooth(img, s, sigma):
    """Gaussian of width sigma (M) over the finite values (normalised convolution; NaNs stay NaN)."""
    G = np.exp(-0.5 * ((s[:, None] - s[None, :]) / sigma) ** 2)
    ok = np.isfinite(img)
    return np.where(ok, (G @ np.where(ok, img, 0.0) @ G.T) / np.maximum(G @ ok @ G.T, 1e-30), np.nan)


def holes(h5):
    """Functions t -> [(x, y, radius)]: the punctures with their horizon radii, or the common horizon."""
    with h5py.File(h5, "r") as f:
        tr = {k: f["track"][k][:] for k in ("t", "x1", "y1", "x2", "y2")}
        hz = {k: (f[k]["t"][:], f[k]["mean_radius"][:]) for k in f if k.startswith("horizon")}
    # the individual horizon: the series that starts first; the common one: the series that starts later
    first = {k: t[np.isfinite(r)][0] for k, (t, r) in hz.items()}
    ind, com = min(first, key=first.get), max(first, key=first.get)
    t_common = first[com]

    def series(k, t, upto=np.inf):
        tt, rr = hz[k]
        ok = np.isfinite(rr) & (tt < upto)
        return float(np.interp(t, tt[ok], rr[ok]))

    def at(t):
        if t >= t_common:
            x = 0.5 * (np.interp(t, tr["t"], tr["x1"]) + np.interp(t, tr["t"], tr["x2"]))
            y = 0.5 * (np.interp(t, tr["t"], tr["y1"]) + np.interp(t, tr["t"], tr["y2"]))
            return [(x, y, series(com, t))]
        r = series(ind, t, t_common)
        return [(np.interp(t, tr["t"], tr["x" + i]), np.interp(t, tr["t"], tr["y" + i]), r) for i in "12"]

    return at, t_common


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("xdmf")
    p.add_argument("h5")
    p.add_argument("out")
    p.add_argument("--start", type=float, default=90.0)
    p.add_argument("--end", type=float, default=np.inf)
    p.add_argument("--at", type=float, default=195.0, help="time of the poster")
    p.add_argument("--extent", type=float, default=60.0, help="radius of the disc shown (M)")
    p.add_argument("--mask", type=float, default=8.0)
    p.add_argument("--vmax", type=float, default=0.035)
    p.add_argument("--height", type=float, default=3.5, help="height (M) drawn for r Re Psi4 = vmax")
    p.add_argument("--smooth", type=float, default=1.0)
    p.add_argument("--points", type=int, default=481, help="points across the sampled square")
    p.add_argument("--width", type=int, default=960)
    p.add_argument("--fps", type=int, default=18)
    p.add_argument("--spin", type=float, default=50.0, help="degrees the camera turns over the film")
    p.add_argument("--cmap", default="RdBu_r")
    p.add_argument("--elevation", type=float, default=34.0, help="camera angle above the plane (degrees)")
    p.add_argument("--poster-only", action="store_true")
    a = p.parse_args()

    outputs = [(t, b) for t, b in read_xdmf(a.xdmf) if a.start - 1e-9 <= t <= a.end + 1e-9]
    times = np.array([t for t, _ in outputs])
    hole_at, _ = holes(a.h5)
    s = np.linspace(-a.extent - 1, a.extent + 1, a.points)  # the square sampled, a little beyond the disc
    X, Y = np.meshgrid(s, s)
    R = np.hypot(X, Y)
    # the surface: a polar mesh (smooth rim), its values interpolated bilinearly from the square
    r, th = np.meshgrid(np.linspace(0, a.extent, a.points // 2), np.linspace(0, 2 * np.pi, 4 * (a.points // 4) + 1))
    px, py = r * np.cos(th), r * np.sin(th)
    ij = [(py - s[0]) / (s[1] - s[0]), (px - s[0]) / (s[1] - s[0])]
    q = np.clip((r - a.mask) / 4.0, 0, 1)
    window = q * q * (3 - 2 * q)  # 0 inside the mask, 1 from mask + 4 on
    cmap = matplotlib.colormaps[a.cmap]

    def surface(k):
        w = composite(outputs[k][1], "psi4_re", s) * R
        w = np.where(R < a.mask, np.nan, w)
        w = smooth(w, s, a.smooth) if a.smooth else w
        w = map_coordinates(np.nan_to_num(w), ij, order=1) * window
        grid = pv.StructuredGrid(px, py, w * a.height / a.vmax)
        grid["w"] = w.ravel(order="F")
        return grid.extract_surface(algorithm="dataset_surface").clean().compute_normals()

    width, height = a.width, int(a.width * 9 / 16) // 2 * 2
    pl = pv.Plotter(off_screen=True, window_size=(width, height))
    pl.set_background(BG)
    pl.enable_anti_aliasing("ssaa")
    elev, dist = np.radians(a.elevation), 2.85 * a.extent

    def camera(t):
        phi = np.radians(-90 + a.spin * (t - times[0]) / max(1.0, times[-1] - times[0]))
        pos = (dist * np.cos(elev) * np.cos(phi), dist * np.cos(elev) * np.sin(phi), dist * np.sin(elev))
        pl.camera_position = [pos, (0, 0, -0.13 * a.extent), (0, 0, 1)]
        pl.camera.view_angle = 30

    def frame(k):
        pl.clear_actors()
        t = times[k]
        pl.add_mesh(surface(k), scalars="w", cmap=cmap, clim=(-a.vmax, a.vmax), smooth_shading=True,
                    show_scalar_bar=False, ambient=0.3, diffuse=0.7, specular=0.15, specular_power=15)
        for x, y, r in hole_at(t):
            pl.add_mesh(pv.Sphere(radius=r, center=(x, y, 0.0), theta_resolution=32, phi_resolution=32),
                        color="#050507", specular=0.6, specular_power=40, smooth_shading=True)
        pl.add_text(f"t = {t:.0f} M", position=(int(0.025 * width), int(0.92 * height)), font_size=11,
                    color="#c8ccd4")
        camera(t)
        return pl.screenshot(return_img=True)

    from PIL import Image
    at = int(np.argmin(np.abs(times - a.at)))
    img = frame(at)
    Image.fromarray(img).save(a.out + "_poster.png", optimize=True)
    Image.fromarray(img).save(a.out + "_poster.webp", quality=85, method=6)
    for ext in ("_poster.png", "_poster.webp"):
        print(f"poster: {a.out}{ext} ({os.path.getsize(a.out + ext) / 1e3:.0f} kB)")
    if a.poster_only:
        return

    frames = tempfile.mkdtemp(prefix="render_surface_")
    n, ramp = len(times), a.fps // 2
    for k in range(n):
        fade = min(1.0, (k + 1) / ramp, (n - k) / ramp)
        im = frame(k)
        Image.fromarray((BG_RGB + fade * (im.astype(float) - BG_RGB)).astype(np.uint8)).save(
            f"{frames}/{k:04d}.png")
        if k % 20 == 0:
            print(f"frame {k}/{n} (t = {times[k]:.0f})", flush=True)
    src = ["ffmpeg", "-y", "-loglevel", "error", "-framerate", str(a.fps), "-i", f"{frames}/%04d.png", "-an"]
    subprocess.run(src + ["-c:v", "libx264", "-preset", "slow", "-crf", "18", "-pix_fmt", "yuv420p",
                          "-movflags", "+faststart", a.out + ".mp4"], check=True)
    enc = subprocess.run(["ffmpeg", "-hide_banner", "-encoders"], capture_output=True, text=True).stdout
    if "libvpx-vp9" in enc:
        subprocess.run(src + ["-c:v", "libvpx-vp9", "-crf", "30", "-b:v", "0", "-row-mt", "1", "-pix_fmt",
                              "yuv420p", a.out + ".webm"], check=True)
    shutil.rmtree(frames)
    for ext in (".mp4", ".webm"):
        if os.path.exists(a.out + ext):
            print(f"movie: {a.out}{ext} ({os.path.getsize(a.out + ext) / 1e6:.1f} MB, {n} frames)")


BG_RGB = np.array([int(BG[i:i + 2], 16) for i in (1, 3, 5)], dtype=float)

if __name__ == "__main__":
    main()
