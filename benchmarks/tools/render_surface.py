#!/usr/bin/env python3
"""The gravitational waves of a black-hole binary as a 3D height surface over the orbital plane (for a web page).

    python3 benchmarks/tools/render_surface.py RUN_fields.xmf RUN.h5 OUT [--start 90] [--end 250] [--at 195]
        [--extent 60] [--mask 8] [--vmax 0.035] [--height 3.5] [--smooth 1.0] [--width 960] [--fps 18] [--spin 50]

RUN_fields.xmf: the plane output (z = 0) of a `fields` observer, as written by
verification/orbiting-binary/runs/binary_r1_movie.toml; RUN.h5: the same run's results (its 'track' series and its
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
first common horizon on (t = 162 for R1), one sphere with its radius. The run finds the horizon of puncture 1
only (the binary is equal-mass and symmetric), so both holes are drawn with that radius (see --closeup for which
horizons are used). The camera turns slowly (--spin degrees over the visualisation).

The honest caveat: the height is the wave signal r Re Psi4 (one polarisation, in the simulation's coordinates),
not a shape of space. Space is not a rubber sheet with this shape; the surface is a graph of a number.

The junk radiation of the initial data has left r < 60 by t = 70-80; the visualisation starts at t = 90 (late inspiral)
and runs through the merger (t = 160) and the ringdown to the end of the run. It fades in and out over half a second, so
that it loops.

--closeup: the black holes close up instead (an illustration), t = 0-200, the disc r <= 6:
    python3 benchmarks/tools/render_surface.py RUN_fields.xmf RUN.h5 OUT --closeup [--field alpha] [--height 2.5]
        [--trail 30] [--at 161]
The surface is the lapse alpha (or --field chi, the conformal factor) of the finest levels in the plane, drawn as
depth: z = -height (1 - alpha), coloured by alpha, with faint level lines alpha = 0.1, 0.2, ... 0.8 to help the
eye read the depth. Two wells orbit, deepen and merge into one. This is the lapse drawn as depth, a gauge
quantity of the simulation (how fast proper time runs at each point of the grid; near zero at the punctures): an
illustration, NOT an embedding diagram of space. In the first few M the lapse changes quickly from its
pre-collapsed initial value (a gauge adjustment). The horizons are glossy dark spheres at the puncture positions,
with their mean coordinate radii; each sphere rests in its well (its centre is the lowest height at which it does
not cut the surface: a placement for the eye, the horizons lie in the plane z = 0). Radii: horizon_2 (puncture 1)
for both holes of the equal-mass pair, using only the horizons found with residual < 0.02; after the last of those
(t = 160, radius 0.29 M; at 162-168 the finder loses the shrinking individual horizon, residual 0.03-1.8 and one
NaN) the radius is held until the common horizon appears (t = 162, radius 0.70 M, growing to 0.84 M by t = 176).
The fading lines are the puncture tracks of the last --trail M, draped on the surface.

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
    """t -> [(x, y, radius)]: the punctures with their horizon radii, or the common horizon; the track."""
    with h5py.File(h5, "r") as f:
        tr = {k: f["track"][k][:] for k in ("t", "x1", "y1", "x2", "y2")}
        hz = {k: (f[k]["t"][:], f[k]["mean_radius"][:], f[k]["residual"][:]) for k in f if k.startswith("horizon")}
    # the individual horizon: the series that starts first; the common one: the series that starts later
    first = {k: t[np.isfinite(r)][0] for k, (t, r, _) in hz.items()}
    ind, com = min(first, key=first.get), max(first, key=first.get)
    t_common = first[com]

    def series(k, t, upto=np.inf):
        """Radius at t from the horizons found with residual < 0.02 (past the last one: held)."""
        tt, rr, res = hz[k]
        ok = np.isfinite(rr) & (res < 0.02) & (tt < upto)
        return float(np.interp(t, tt[ok], rr[ok]))

    def at(t):
        if t >= t_common:
            x = 0.5 * (np.interp(t, tr["t"], tr["x1"]) + np.interp(t, tr["t"], tr["x2"]))
            y = 0.5 * (np.interp(t, tr["t"], tr["y1"]) + np.interp(t, tr["t"], tr["y2"]))
            return [(x, y, series(com, t))]
        r = series(ind, t, t_common)
        return [(np.interp(t, tr["t"], tr["x" + i]), np.interp(t, tr["t"], tr["y" + i]), r) for i in "12"]

    return at, tr


def polar(extent, n):
    """A polar mesh of the disc of radius extent: x, y, r (n/2 radii x n angles)."""
    r, th = np.meshgrid(np.linspace(0, extent, n // 2), np.linspace(0, 2 * np.pi, 4 * (n // 4) + 1))
    return r * np.cos(th), r * np.sin(th), r


def to_mesh(img, s, px, py):
    """Bilinear interpolation of img (on the square s x s) to the points (px, py)."""
    return map_coordinates(img, [(py - s[0]) / (s[1] - s[0]), (px - s[0]) / (s[1] - s[0])], order=1)


def surface_mesh(px, py, z, value):
    grid = pv.StructuredGrid(px, py, z)
    grid["v"] = value.ravel(order="F")
    return grid.extract_surface(algorithm="dataset_surface").clean().compute_normals()


def sphere(pl, x, y, z, r):
    pl.add_mesh(pv.Sphere(radius=r, center=(x, y, z), theta_resolution=48, phi_resolution=48), color="#101118",
                smooth_shading=True, ambient=0.0, diffuse=0.5, specular=1.0, specular_power=30)


def waves(a, outputs, hole_at, _):
    """The wave surface: draw(pl, k) and the camera (distance, focus height)."""
    s = np.linspace(-a.extent - 1, a.extent + 1, a.points)  # the square sampled, a little beyond the disc
    R = np.hypot(*np.meshgrid(s, s))
    px, py, r = polar(a.extent, a.points)
    q = np.clip((r - a.mask) / 4.0, 0, 1)
    window = q * q * (3 - 2 * q)  # 0 inside the mask, 1 from mask + 4 on

    def draw(pl, k):
        w = composite(outputs[k][1], "psi4_re", s) * R
        w = np.where(R < a.mask, np.nan, w)
        w = smooth(w, s, a.smooth) if a.smooth else w
        w = to_mesh(np.nan_to_num(w), s, px, py) * window
        pl.add_mesh(surface_mesh(px, py, w * a.height / a.vmax, w), scalars="v", cmap=a.cmap,
                    clim=(-a.vmax, a.vmax), smooth_shading=True, show_scalar_bar=False, ambient=0.3, diffuse=0.7,
                    specular=0.15, specular_power=15)
        for x, y, rh in hole_at(outputs[k][0]):
            sphere(pl, x, y, 0.0, rh)

    return draw, 2.85 * a.extent, -0.13 * a.extent


def closeup(a, outputs, hole_at, track):
    """The close-up: the lapse (or chi) as depth, the horizons in the wells, fading trails of the punctures."""
    s = np.linspace(-a.extent - 0.5, a.extent + 0.5, a.points)
    px, py, _ = polar(a.extent, a.points)
    cmap = CLOSEUP_CMAP if a.cmap == "closeup" else a.cmap

    def draw(pl, k):
        t = outputs[k][0]
        f = composite(outputs[k][1], a.field, s)
        depth = -a.height * (1 - f)  # the depth drawn: -height (1 - alpha)
        mesh = surface_mesh(px, py, to_mesh(depth, s, px, py), to_mesh(f, s, px, py))
        pl.add_mesh(mesh.contour(np.arange(0.1, 0.85, 0.1), scalars="v").translate((0, 0, 0.02)),
                    color="#e8ecf4", opacity=0.3,
                    line_width=1.0, lighting=False)  # level lines of the field, to read the depth
        pl.add_mesh(mesh, scalars="v",
                    cmap=cmap, clim=(0, 0.9), smooth_shading=True, show_scalar_bar=False, ambient=0.25,
                    diffuse=0.75, specular=0.1, specular_power=20)
        for x, y, rh in hole_at(t):
            # the sphere rests in its well: the lowest centre height at which it does not cut the surface
            d, th = np.meshgrid(np.linspace(0, rh, 12), np.linspace(0, 2 * np.pi, 24))
            under = to_mesh(depth, s, x + d * np.cos(th), y + d * np.sin(th)) + np.sqrt(rh * rh - d * d)
            sphere(pl, x, y, float(under.max()), rh)
        m = (track["t"] <= t) & (track["t"] >= t - a.trail)
        if a.trail > 0 and m.sum() >= 2:
            for i in "12":
                x, y = track["x" + i][m], track["y" + i][m]
                pts = np.c_[x, y, to_mesh(depth, s, x, y) + 0.04]
                line = pv.lines_from_points(pts)
                line["age"] = 1 - (t - track["t"][m]) / a.trail
                pl.add_mesh(line, color="#ffe2a8", opacity=line["age"] ** 1.5, line_width=2.5, lighting=False)

    return draw, 2.8 * a.extent, -0.3 * a.height


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("xdmf")
    p.add_argument("h5")
    p.add_argument("out")
    p.add_argument("--closeup", action="store_true", help="the black holes close up, the lapse as depth")
    p.add_argument("--start", type=float, help="first time (default 90; close-up 0)")
    p.add_argument("--end", type=float, help="last time (default: the end of the run; close-up 200)")
    p.add_argument("--at", type=float, help="time of the poster (default 195; close-up 161)")
    p.add_argument("--extent", type=float, help="radius of the disc shown (M; default 60, close-up 6)")
    p.add_argument("--mask", type=float, default=8.0)
    p.add_argument("--vmax", type=float, default=0.035)
    p.add_argument("--height", type=float, help="height (M) drawn for r Re Psi4 = vmax (default 3.5); close-up: "
                   "depth drawn for alpha = 0 (default 2.5)")
    p.add_argument("--field", default="alpha", help="close-up: the field drawn as depth (alpha or chi)")
    p.add_argument("--trail", type=float, default=30.0, help="close-up: length of the puncture trails (M)")
    p.add_argument("--smooth", type=float, default=1.0)
    p.add_argument("--points", type=int, help="points across the sampled square (default 481; close-up 241)")
    p.add_argument("--width", type=int, default=960)
    p.add_argument("--fps", type=int, help="frames per second (default 18; close-up 20)")
    p.add_argument("--spin", type=float, help="degrees the camera turns over the visualisation (default 50; close-up 60)")
    p.add_argument("--cmap", help="colour map (default RdBu_r; close-up 'closeup', pale wells to dark slate)")
    p.add_argument("--elevation", type=float, help="camera angle above the plane (degrees; default 34; close-up 30)")
    p.add_argument("--poster-only", action="store_true")
    a = p.parse_args()
    defaults = dict(start=0.0, end=200.0, at=161.0, extent=6.0, height=2.5, points=241, fps=20, spin=60.0,
                    cmap="closeup", elevation=32.0) if a.closeup else \
        dict(start=90.0, end=np.inf, at=195.0, extent=60.0, height=3.5, points=481, fps=18, spin=50.0,
             cmap="RdBu_r", elevation=34.0)
    for k, v in defaults.items():
        if getattr(a, k) is None:
            setattr(a, k, v)

    outputs = [(t, b) for t, b in read_xdmf(a.xdmf) if a.start - 1e-9 <= t <= a.end + 1e-9]
    times = np.array([t for t, _ in outputs])
    hole_at, track = holes(a.h5)
    draw, dist, focus = (closeup if a.closeup else waves)(a, outputs, hole_at, track)

    width, height = a.width, int(a.width * 9 / 16) // 2 * 2
    pl = pv.Plotter(off_screen=True, window_size=(width, height))
    pl.set_background(BG)
    pl.enable_anti_aliasing("ssaa")
    elev = np.radians(a.elevation)

    def frame(k):
        pl.clear_actors()
        t = times[k]
        draw(pl, k)
        pl.add_text(f"t = {t:.0f} M", position=(int(0.025 * width), int(0.92 * height)), font_size=11,
                    color="#c8ccd4")
        phi = np.radians(-90 + a.spin * (t - times[0]) / max(1.0, times[-1] - times[0]))
        lift = focus if a.closeup else 0.0  # the close-up camera looks along the elevation at the focus
        pos = (dist * np.cos(elev) * np.cos(phi), dist * np.cos(elev) * np.sin(phi), dist * np.sin(elev) + lift)
        pl.camera_position = [pos, (0, 0, focus), (0, 0, 1)]
        pl.camera.view_angle = 30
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


CLOSEUP_CMAP = matplotlib.colors.LinearSegmentedColormap.from_list(
    "closeup", ["#f4e7c8", "#c58a5e", "#4a5a86", "#1c2438"])  # alpha = 0 (pale) to 0.9 (dark slate)
BG_RGB = np.array([int(BG[i:i + 2], 16) for i in (1, 3, 5)], dtype=float)

if __name__ == "__main__":
    main()
