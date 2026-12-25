"""Animation: a clean gravitational wave leaves through the edge of the cube with today's radiative condition, in the study's model problem (cube.py: Einstein's
equations for very weak fields). Left the wave, right how far the constraints are violated: nothing until the wave meets the edge.

    python3 render_film.py OUT [N]  N points per half side (default 40: about 3 minutes and 6 GB)

Writes OUT.mp4, OUT.webm, OUT_poster.webp and OUT.txt (largest violation inside and the wave's size against time)."""
import os, subprocess, sys, tempfile
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LogNorm
import cube as q

L, END, FRAMES, FPS = 6.0, 14.0, 168, 16


def solve(n):
    m, c = q.build(n, L, "today")
    con = q.observers(c, 1e9)[0]
    u = q.quadrupole(c)
    steps = int(np.ceil(END / FRAMES / (0.25 * c.h)))
    dt = END / FRAMES / steps
    out = []
    for k in range(FRAMES + 1):
        v = np.sqrt(((con @ u).reshape(-1, c.npts)**2).sum(0)).reshape((n,) * 3)
        wave = u.reshape(22, n, n, n)[16, :, :, 0]
        out.append((k * END / FRAMES, wave * np.maximum(1, c.r.reshape((n,) * 3)[:, :, 0]), v[:, :, 0], np.abs(u[16 * c.npts:]).max(), v.max(), np.sqrt((v**2).mean())))
        for _ in range(steps):
            a = m @ u; b = m @ (u + dt / 2 * a); d = m @ (u + dt / 2 * b); e = m @ (u + dt * d)
            u = u + dt / 6 * (a + 2 * b + 2 * d + e)
    return out


def whole(p):  # the plane from its quarter: both quantities are even in x and y
    p = np.concatenate([p[::-1], p], 0)
    return np.concatenate([p[:, ::-1], p], 1).T


def draw(row, path):
    t, wave, bad = row[:3]
    plt.rcParams.update({"font.size": 15, "text.color": "#e8eef4", "axes.labelcolor": "#e8eef4", "xtick.color": "#e8eef4", "ytick.color": "#e8eef4"})
    fig, ax = plt.subplots(1, 2, figsize=(12, 6.6), dpi=80, facecolor="#0b0d12")
    fig.subplots_adjust(left=0.02, right=0.98, top=0.86, bottom=0.06, wspace=0.05)
    box = dict(extent=(-L, L, -L, L), origin="lower", interpolation="bicubic")
    a = ax[0].imshow(whole(wave), cmap="RdBu_r", vmin=-0.45, vmax=0.45, **box)
    b = ax[1].imshow(np.maximum(whole(bad), 1e-4), cmap="inferno", norm=LogNorm(1e-3, 0.3), **box)
    for x, name, im, ticks in ((ax[0], "the wave", a, [-0.4, 0, 0.4]), (ax[1], "Einstein's constraints violated by", b, [1e-3, 1e-2, 1e-1])):
        x.set(xticks=[], yticks=[]); x.set_title(name, fontsize=18, pad=8)
        for s in x.spines.values():
            s.set(color="#e8eef4", linewidth=2)
        bar = fig.colorbar(im, ax=x, orientation="horizontal", fraction=0.045, pad=0.025, ticks=ticks)
        bar.outline.set_edgecolor("#4a5866")
        bar.ax.set_xticklabels([f"{v:g}" for v in ticks])
    fig.suptitle(f"t = {t:4.1f}      a model problem with very weak waves", x=0.02, ha="left", fontsize=15, y=0.975)
    fig.savefig(path, facecolor=fig.get_facecolor()); plt.close(fig)


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    out, n = args[0], int(args[1]) if len(args) > 1 else 40
    rows = solve(n)
    with open(out + ".txt", "w") as f:
        f.write(f"# {n} points per half side, half side {L:g}; time, the wave's largest value (1 at the start), largest violation, its root mean square\n")
        f.writelines(f"{r[0]:6.3f} {r[3]:9.5f} {r[4]:9.6f} {r[5]:9.6f}\n" for r in rows)
    with tempfile.TemporaryDirectory() as d:
        for k, r in enumerate(rows):
            draw(r, f"{d}/{k:04d}.png")
        run = lambda *c: subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-framerate", str(FPS), "-i", f"{d}/%04d.png", *c], check=True)
        run("-c:v", "libx264", "-crf", "21", "-preset", "slow", "-pix_fmt", "yuv420p", "-movflags", "+faststart", out + ".mp4")
        run("-c:v", "libvpx-vp9", "-pix_fmt", "yuv420p", "-crf", "34", "-b:v", "0", "-row-mt", "1", out + ".webm")
        for k in (30, 60, 84, 130):
            os.replace(f"{d}/{k:04d}.png", f"{out}_{k}.png")
        subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-i", f"{out}_84.png", "-c:v", "libwebp", "-quality", "82", out + "_poster.webp"], check=True)
