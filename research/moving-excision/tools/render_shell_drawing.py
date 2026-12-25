#!/usr/bin/env python3
"""A DRAWING of the principle, not a simulation: a hole cut out of a fixed grid (top), and the same hole with a spherical shell
that moves with it (bottom). Nothing here is computed from Einstein's equations.

    python3 research/moving-excision/tools/render_shell_drawing.py OUT [--fps 24] [--frame K]

Writes OUT.mp4, OUT.webm and OUT_poster.webp; with --frame only that frame, as OUT_K.png.
"""
import argparse, os, subprocess, tempfile
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Circle

INK, SOFT, GRID, BLUE, ORANGE, RED = "#1b2733", "#4a5866", "#9aa7b3", "#2a78d6", "#eb6834", "#c22f2f"
H = 0.5                                    # spacing of the fixed grid
HORIZON, CUT = 1.75, 1.30                  # the horizon; the edge of what is cut out, inside it
OUTER, TAKEN, FED = 3.25, 2.20, 2.85       # the shell's outer edge; fixed points inside TAKEN are not used, up to FED they get the shell's values
WIDE, HIGH, START, WAY = 8.0, 3.7, -3.6, 7.2
MOVE, HOLD, FADE = 9.0, 1.2, 0.9           # seconds: moving, standing at each end, how long a freshly uncovered point is marked


def frame(ax, t, shell):
    ax.clear()
    ax.set(xlim=(-WIDE, WIDE), ylim=(-HIGH, HIGH), aspect="equal", xticks=[], yticks=[])
    for s in ax.spines.values():
        s.set_color("#d9e1e8")
    at = lambda t: START + WAY * np.clip((t - HOLD) / MOVE, 0, 1)
    c, before = at(t), at(t - FADE)
    k = np.arange(-20, 21) * H + H / 2
    x, y = (a.ravel() for a in np.meshgrid(k, k))
    r, old = np.hypot(x - c, y), np.hypot(x - before, y)
    edge = TAKEN if shell else CUT
    used, fresh = r >= edge, (r >= edge) & (old < edge)
    ax.add_patch(Circle((c, 0), CUT, fc=INK, ec="none", zorder=1))
    if shell:
        for a in np.linspace(0, 2 * np.pi, 40, endpoint=False):
            ax.plot(c + np.array([CUT, OUTER]) * np.cos(a), np.array([CUT, OUTER]) * np.sin(a), color=BLUE, lw=0.7, alpha=0.75, zorder=2)
        for q in np.linspace(CUT, OUTER, 7):
            ax.add_patch(Circle((c, 0), q, fc="none", ec=BLUE, lw=1.8 if q in (CUT, OUTER) else 0.7, alpha=0.9, zorder=2))
    ax.add_patch(Circle((c, 0), HORIZON, fc="none", ec=INK, lw=2, ls=(0, (4, 2)), zorder=5))
    plain = used & ~fresh
    if shell:
        fed = used & (r < FED)
        plain &= ~fed
        ax.scatter(x[fed], y[fed], s=36, c=ORANGE, lw=0, zorder=4)
    ax.scatter(x[plain], y[plain], s=16, c=GRID, lw=0, zorder=3)
    if not shell and fresh.any():
        ax.scatter(x[fresh], y[fresh], s=64, marker="s", fc="white", ec=RED, lw=2, zorder=6)
        ax.scatter(x[fresh], y[fresh], s=30, marker="x", c=RED, lw=1.6, zorder=7)
    ax.set_title("With a shell that moves along" if shell else "A hole cut out of a fixed grid", loc="left", fontsize=21, color=INK, weight="bold", pad=8)
    dot = lambda c, s, **k: Line2D([], [], ls="", marker=k.pop("marker", "o"), color=c, ms=s, **k)
    keys = [(Line2D([], [], color=INK, lw=2, ls=(0, (4, 2))), "horizon")]
    keys += [(Line2D([], [], color=BLUE, lw=1.8), "shell"), (dot(ORANGE, 6), "value from the shell")] if shell else \
        [(dot(RED, 8, marker="s", mfc="white", mew=2), "just uncovered: no value yet")]
    keys.append((dot(GRID, 5), "fixed grid"))
    ax.legend(*zip(*keys), loc="upper center", bbox_to_anchor=(0.5, -0.01), ncol=len(keys), frameon=False, fontsize=17, labelcolor=SOFT, handletextpad=0.5, columnspacing=1.4)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("out"); p.add_argument("--fps", type=int, default=24); p.add_argument("--frame", type=int)
    a = p.parse_args()
    fig, axes = plt.subplots(2, 1, figsize=(10, 11.625), dpi=96)
    fig.subplots_adjust(left=0.02, right=0.98, top=0.95, bottom=0.105, hspace=0.27)
    fig.text(0.98, 0.014, "A drawing of the principle, not a simulation", ha="right", fontsize=15, color=SOFT, style="italic")

    def draw(k, path):
        for ax, shell in zip(axes, (False, True)):
            frame(ax, k / a.fps, shell)
        fig.savefig(path)
    if a.frame is not None:
        return draw(a.frame, f"{a.out}_{a.frame}.png")
    with tempfile.TemporaryDirectory() as d:
        n = int((MOVE + 2 * HOLD) * a.fps)
        for k in range(n):
            draw(k, f"{d}/{k:04d}.png")
        run = lambda *c: subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-framerate", str(a.fps), "-i", f"{d}/%04d.png", *c], check=True)
        run("-c:v", "libx264", "-crf", "22", "-preset", "slow", "-pix_fmt", "yuv420p", "-movflags", "+faststart", a.out + ".mp4")
        run("-c:v", "libvpx-vp9", "-pix_fmt", "yuv420p", "-crf", "36", "-b:v", "0", "-row-mt", "1", a.out + ".webm")
        subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-i", f"{d}/{n // 2:04d}.png", "-c:v", "libwebp", "-quality", "82", a.out + "_poster.webp"], check=True)


if __name__ == "__main__":
    main()
