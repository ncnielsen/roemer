#!/usr/bin/env python3
"""The film of the moving hole with its shell and its box, from the file of examples/shells_gh_film.rs (docs/plan_shells_s3_motion.md, note 3). An illustration, not judged.

    python3 tools/film_shells_s3_motion.py FILM.f32 OUT [--fps 20] [--hold 1.5] [--frame K]

Writes OUT.mp4, OUT.webm, OUT_poster.webp and OUT_caption.txt, 1280 pixels wide; with --frame only that frame, as OUT_K.png (negative: from the end).
The picture moves with the hole; the lines of the left panel, 1M apart, are at rest. Needs numpy, matplotlib, ffmpeg.
"""
import argparse, json, os, subprocess, tempfile
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import LineCollection
from matplotlib.colors import LogNorm, Normalize
from matplotlib.patches import Ellipse, Rectangle

INK, SOFT, DISC, EDGE = "#1b2733", "#4a5866", "#8b97a3", "#eb6834"
VIEW = 5.35                         # half the width of what is seen around the hole
LAPSE = Normalize(0.4, 1.0)
LIMIT = 1e-8, 1e-2                  # the error's colours, the same in every film


def read(path):
    with open(path, "rb") as f:
        head = json.loads(f.readline())
        start = f.tell()
    box, shell = (head["nx"], head["ny"]), (head["nr"], len(head["angles"]))
    length = 3 + 2 * box[0] * box[1] + 2 * shell[0] * shell[1]
    count = (os.path.getsize(path) - start) // (4 * length)
    return head, np.memmap(path, "<f4", "r", start, (count, length)), box, shell


def status(path):
    """Words for a run that has not reached its end."""
    try:
        last = open(path[:-4] + ".csv").read().splitlines()[-1]
    except OSError:
        return ""
    return "the run broke off" if last.startswith("# stopped") else "" if last.startswith("# completed") else "the run is not finished"


class Film:
    def __init__(self, path):
        self.head, self.data, self.box, self.shell = read(path)
        h = self.head
        self.g, self.h, self.end, self.words = h["gamma"], h["h"], float(self.data[-1, 1]), status(path)
        # corners of the cells
        a = np.array(h["angles"])
        self.ring = np.append(a, a[0] + 2 * np.pi) - np.pi / len(a)
        self.radii = h["r_in"] + (np.arange(h["nr"] + 1) - 0.5) * self.h
        self.radii[0], self.radii[-1] = h["r_in"], h["r_out"]
        plt.rcParams.update({"font.family": "sans-serif", "font.size": 12, "text.color": INK, "axes.labelcolor": SOFT, "xtick.color": SOFT, "ytick.color": SOFT, "axes.edgecolor": SOFT})
        self.fig = plt.figure(figsize=(12.8, 8.0), dpi=100, facecolor="white")
        self.ax = [self.fig.add_axes(r) for r in ([0.05, 0.265, 0.395, 0.632], [0.54, 0.265, 0.395, 0.632])]
        self.bars = [self.fig.add_axes(r) for r in ([0.4505, 0.265, 0.0105, 0.632], [0.9405, 0.265, 0.0105, 0.632])]
        self.strip = self.fig.add_axes([0.05, 0.085, 0.885, 0.12])

    def split(self, k):
        d, (nx, ny), (nr, na) = np.array(self.data[k]), self.box, self.shell
        b = d[3:3 + 2 * nx * ny].reshape(2, nx, ny)
        s = d[3 + 2 * nx * ny:].reshape(2, nr, na)
        return d[0], d[1], d[2], b, s

    def ellipse(self, c, r, **kw):
        return Ellipse((c, 0), 2 * r / self.g, 2 * r, **kw)

    def panel(self, ax, c, x0, box, shell, cmap, norm):
        nx, ny = self.box
        x = x0 + (np.arange(nx + 1) - 0.5) * self.h
        y = self.head["y0"] + (np.arange(ny + 1) - 0.5) * self.h
        ax.pcolormesh(x, y, np.ma.masked_invalid(box).T, cmap=cmap, norm=norm, rasterized=True)
        X = c + np.outer(self.radii, np.cos(self.ring)) / self.g
        Y = np.outer(self.radii, np.sin(self.ring))
        m = ax.pcolormesh(X, Y, shell, cmap=cmap, norm=norm, zorder=2)
        ax.add_patch(self.ellipse(c, self.head["r_in"], fc=DISC, ec=INK, lw=1, zorder=4))
        ax.set(xlim=(c - VIEW, c + VIEW), ylim=(-VIEW, VIEW), aspect="equal")
        ticks = [t for t in range(int(np.ceil(c - VIEW)), int(c + VIEW) + 1) if t % 2 == 0]
        ax.set_xticks(ticks, [f"{t}".replace("-", "−") for t in ticks])
        ax.set_yticks([-4, -2, 0, 2, 4])
        ax.tick_params(length=3)
        return m, X, Y

    def words_in(self, ax, c):
        ax.text(c, 0, "cut out", ha="center", va="center", color=INK, fontsize=11, zorder=7)
        if ax is self.ax[0]:
            ax.text(c, -2.95, "shell", ha="center", va="center", color="white", fontsize=12, zorder=7)
            ax.text(c - 4.7, 4.65, "box", va="center", color=INK, fontsize=12, zorder=7)
        else:
            ax.text(c, -2.15, "horizon", ha="center", va="center", color="white", fontsize=12, zorder=7)

    def draw(self, k, path):
        t, c, x0, box, shell = self.split(k)
        for a in (*self.ax, *self.bars, self.strip):
            a.clear()
        left, right = self.ax
        m, X, Y = self.panel(left, c, x0, box[0], shell[0], "cividis", LAPSE)
        still = np.arange(np.floor(c - VIEW), c + VIEW + 1)
        left.vlines(still, -VIEW, VIEW, color="white", lw=0.6, alpha=0.45, zorder=1)
        left.hlines(np.arange(-5, 6), c - VIEW, c + VIEW, color="white", lw=0.6, alpha=0.45, zorder=1)
        lines = [np.stack([X[i], Y[i]], 1) for i in range(0, len(X))] + [np.stack([X[:, j], Y[:, j]], 1) for j in range(X.shape[1] - 1)]
        left.add_collection(LineCollection(lines, colors="white", linewidths=0.45, alpha=0.75, zorder=3))
        left.add_patch(self.ellipse(c, self.head["r_out"], fill=False, ec="white", lw=1.6, zorder=3))
        m2, _, _ = self.panel(right, c, x0, np.maximum(box[1], LIMIT[0]), np.maximum(shell[1], LIMIT[0]), "magma", LogNorm(*LIMIT))
        half = self.head["half"]
        mid = x0 + 3 * self.h + half
        for a in self.ax:
            a.add_patch(self.ellipse(c, self.head["horizon"], fill=False, ec="white", lw=1.6, ls=(0, (4, 3)), zorder=5))
            a.add_patch(Rectangle((mid - half, -half), 2 * half, 2 * half, fill=False, ec=EDGE, lw=1.8, zorder=6))
        left.set_title("Lapse: how fast clocks run", loc="left", fontsize=13)
        right.set_title("Error of the metric against the exact solution", loc="left", fontsize=13)
        left.set_ylabel("y (M)", labelpad=-4)
        self.fig.colorbar(m, cax=self.bars[0], extend="neither")
        self.fig.colorbar(m2, cax=self.bars[1])
        self.words_in(left, c)
        self.words_in(right, c)
        for b in self.bars:
            b.tick_params(length=3, labelsize=11)
        # the whole path
        s = self.strip
        # to scale; above and below, the box reaches beyond it
        wide = max(self.end, 50) + 2 * half + 1
        high = wide * 0.12 * 800 / (0.885 * 1280)
        s.set(xlim=(-half - 0.5, wide - half - 0.5), ylim=(-high / 2, high / 2), yticks=[])
        s.add_patch(Rectangle((mid - half, -half), 2 * half, 2 * half, fc="#fdf0ea", ec=EDGE, lw=1.5))
        s.add_patch(self.ellipse(c, self.head["r_out"], fc="#9db7d6", ec="none"))
        s.add_patch(self.ellipse(c, self.head["r_in"], fc=INK, ec="none"))
        s.annotate("", (max(self.end, c + 0.01), 0), (c, 0), arrowprops=dict(arrowstyle="-", color=SOFT, lw=1, ls=":"), zorder=0)
        s.spines[["top", "left", "right"]].set_visible(False)
        s.tick_params(length=3)
        s.set_xlabel("x (M), the same numbers as above: the grid is at rest, the hole crosses it", labelpad=2)
        last = f"  –  {self.words}" if self.words and k == len(self.data) - 1 else ""
        self.fig.texts.clear()
        self.fig.text(0.05, 0.945, f"A black hole moving at {self.head['v']:g} of the speed of light", fontsize=16, weight="bold")
        self.fig.text(0.935, 0.945, f"t = {t:.1f} M{last}", fontsize=15, ha="right", family="monospace" if not last else None)
        self.fig.savefig(path)

    def caption(self):
        v, n, t = self.head["v"], self.head["n"], float(self.data[-1, 0])
        broke = f" {self.words[0].upper()}{self.words[1:]} at {t:.0f} M." if "broke" in self.words else f" {self.words[0].upper()}{self.words[1:]} yet." if self.words else ""
        return (
            f"A black hole with spin 0.7 moves at {v:g} of the speed of light through a grid that stands still. The film is computed with Einstein's equations in full, on {n} grid steps per M, and covers {t:.0f} M. "
            "Both panels show the plane in which the hole moves, and the picture travels with the hole; the faint square lines on the left stand still. "
            "On the left, colour shows the lapse, which says how fast clocks run. The hole carries its own round grid, the shell, drawn with its grid lines. "
            "The grey disc is cut out of the calculation; it lies inside the horizon (dashed), so nothing that happens there can reach the outside. "
            f"Disc, horizon and shell are {self.g:.2f} times shorter along the motion than across it, as relativity demands. The orange square is the edge of the box in which the fixed grid is calculated, and it follows the hole. "
            "On the right, colour shows how far the calculated metric is from the exact solution, in powers of ten; the exact solution is known for a single moving hole. "
            f"The strip below shows the whole path. The film is an illustration; the judged tests are separate runs.{broke}"
        )


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("film")
    ap.add_argument("out")
    ap.add_argument("--fps", type=int, default=20)
    ap.add_argument("--hold", type=float, default=1.5, help="seconds the last frame stands")
    ap.add_argument("--frame", type=int)
    a = ap.parse_args()
    f = Film(a.film)
    n = len(f.data)
    if a.frame is not None:
        k = a.frame % n
        f.draw(k, f"{a.out}_{k}.png")
        return
    with tempfile.TemporaryDirectory(dir=os.path.dirname(os.path.abspath(a.out))) as tmp:
        for k in range(n):
            f.draw(k, f"{tmp}/{k:04d}.png")
        run = ["ffmpeg", "-v", "error", "-y", "-threads", "2"]
        src = ["-framerate", str(a.fps), "-i", f"{tmp}/%04d.png", "-vf", f"tpad=stop_mode=clone:stop_duration={a.hold},format=yuv420p"]
        for end, opt in (("mp4", ["-c:v", "libx264", "-preset", "slow", "-movflags", "+faststart"]), ("webm", ["-c:v", "libvpx-vp9", "-b:v", "0", "-row-mt", "1"])):
            # stronger compression until the file is below 5 MB
            for crf in ((23, 27, 31, 35) if end == "mp4" else (33, 38, 43, 48)):
                subprocess.run([*run, *src, *opt, "-crf", str(crf), f"{a.out}.{end}"], check=True)
                if os.path.getsize(f"{a.out}.{end}") < 5e6:
                    break
            else:
                raise SystemExit(f"{a.out}.{end} is still above 5 MB")
            print(f"{a.out}.{end}: {os.path.getsize(f'{a.out}.{end}') / 1e6:.2f} MB, crf {crf}")
        subprocess.run([*run, "-i", f"{tmp}/{2 * (n - 1) // 3:04d}.png", "-quality", "85", f"{a.out}_poster.webp"], check=True)
    open(f"{a.out}_caption.txt", "w").write(f.caption() + "\n")


if __name__ == "__main__":
    main()
