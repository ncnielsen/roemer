#!/usr/bin/env python3
"""Film of the scalar-induced gravitational waves: density contrast and one wave component in a slice (Study 6).

    python3 studies/scalar-induced-gw/tools/render_film.py OUT RUN.h5 [--fields DIR] [--at 6.3] [--stills T ...]

RUN.h5: the output file of runs/sigw_n256_a1e-3_film.toml (the run of sigw_n256_a1e-3_seed2.toml with a `fields`
observer and nothing else changed). DIR: its per-output planes NNNNNN.h5, by default RUN_fields/ beside RUN.h5.

Layout, 960 × 1036 pixels:
  left:   the density contrast δ in the plane z = L/2, one colour scale for the whole film (±0.25; berlin);
  right:  the transverse-traceless wave component h_xy^TT in the same plane (vanimo). Its colour scale follows the
          waves down: in this run the plane's r.m.s. peaks near k⋆τ ≈ 6 and then falls, while the box expands, by a
          factor of about 14 to the end. A fixed scale would leave the second half nearly blank, so the scale is the
          smallest of ±1, 2, 5 × 10⁻ⁿ that holds 99 % of the plane's values at this and every later output (the
          plane's mean is not zero: the longest waves dominate h). It never grows; here it steps down four times
          (k⋆τ = 7.8, 22.2, 59.3, 105.8), and each step is shown in yellow for two seconds;
  below:  the spectrum Ω_GW(k)/A_ζ² of the series `gw_spectrum` (metric estimator), every curve measured up to the
          picture's time: the latest bright, earlier ones faint. It is measured every k⋆τ ≈ 12.6 only.
Each panel is the whole periodic box, side L = 2π in the run's comoving units; the bar is 2π/k⋆ = L/20, the
wavelength at the peak of the density waves' spectrum. Clock: conformal time k⋆τ (k⋆ = 20, so τ = 2π is
k⋆τ = 40π) and the scale factor a (volume average, `flrw` series, a = 1 at the start).

No picture is interpolated in time: each output (every τ = 0.0314, k⋆τ = 0.63) is shown for --hold ticks of a
24-a-second film, the first --slow outputs for --hold-start ticks. A wave at the spectrum's peak (k = 2k⋆/√3)
has a period of about nine outputs; much shorter waves are sampled too seldom to follow.

Writes OUT.mp4 (H.264, yuv420p, faststart, no audio), OUT.webm (VP9), OUT_poster.png/.webp at time --at (τ).
With --stills it only writes OUT_tN.NNN.png at the outputs nearest the given times τ.
"""
import argparse
import glob
import os
import shutil
import subprocess
import tempfile

import h5py
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

FPS = 24
LADDER = np.array([m * 10.0 ** e for e in range(-8, 2) for m in (1, 2, 5)])


def sci(x):
    """5×10⁻⁴ for 5e-4."""
    e = int(np.floor(np.log10(x) + 1e-9))
    m = x / 10 ** e
    sup = str(e).translate(str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹"))
    return (f"{m:.0f}×" if abs(m - 1) > 1e-9 else "") + f"10{sup}"


def load(run, fdir):
    with h5py.File(run, "r") as f:
        s = f["gw_spectrum"]
        n = sum(1 for c in s.attrs["columns"].decode().split(",") if c.startswith("omega_"))
        st = s["t"][:]
        om = np.array([s[f"omega_{i}"][:] for i in range(1, n + 1)]).T
        k = np.array([f["gw_spectrum_k"][f"k_{i}"][0] for i in range(1, n + 1)])
        ft, fa = f["flrw"]["t"][:], f["flrw"]["a_V"][:]
        text = f.attrs["run_file"].decode()
        a_zeta = k_star = None
        for line in text.splitlines():
            key = line.split("#")[0].split("=")
            if len(key) == 2 and key[0].strip() == "a_zeta":
                a_zeta = float(key[1])
            if len(key) == 2 and key[0].strip() == "k_star":
                k_star = float(key[1])
    paths = sorted(glob.glob(os.path.join(fdir, "[0-9]" * 6 + ".h5")))
    if not paths:
        raise SystemExit(f"no NNNNNN.h5 in {fdir}")
    times, delta, h = [], [], []
    for p in paths:
        with h5py.File(p, "r") as f:
            boxes = [b for b in f if b.startswith("level")]
            if len(boxes) != 1:
                raise SystemExit(f"{p}: expected one box, found {boxes}")
            g = f[boxes[0]]
            times.append(float(f.attrs["time"]))
            delta.append(g["delta"][0].astype(np.float64))
            h.append(g["hTT_xy"][0].astype(np.float64))
            side = g.attrs["spacing"] * g["delta"].shape[-1]
    times = np.array(times)
    dt = np.diff(times)
    # an output falls on the first step at or after its time, so the spacing varies by up to a step (0.031 to 0.037
    # for every = 0.0314), and the last one, at t_end, may come sooner; a missing output would double it
    if len(dt) > 2 and dt[:-1].max() > 1.5 * np.median(dt):
        raise SystemExit("an output seems to be missing")
    return dict(t=times, delta=np.array(delta), h=np.array(h), side=side, st=st, om=om, k=k,
                a=np.interp(times, ft, fa), a_zeta=a_zeta, k_star=k_star)


def h_scales(h):
    """Colour scale of h per output: the smallest ladder value ≥ the 99th percentile of |h| at this and every later output."""
    big = np.percentile(np.abs(h.reshape(len(h), -1)), 99, axis=1)
    need = np.maximum.accumulate(big[::-1])[::-1]
    return np.array([LADDER[np.searchsorted(LADDER, x - 1e-15)] for x in need])


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("out")
    p.add_argument("run")
    p.add_argument("--fields", help="folder of the planes (default RUN_fields/)")
    p.add_argument("--delta", type=float, default=0.25, help="colour scale of δ, ±")
    p.add_argument("--at", type=float, default=6.3, help="time τ of the poster (default: the end)")
    p.add_argument("--stills", type=float, nargs="+")
    p.add_argument("--width", type=int, default=960, help="pixels")
    p.add_argument("--hold", type=int, default=3, help="ticks of 1/24 s each output is shown")
    p.add_argument("--hold-start", type=int, default=8)
    p.add_argument("--slow", type=int, default=8, help="outputs at the start shown for --hold-start ticks")
    p.add_argument("--hold-end", type=float, default=2.5, help="seconds the last picture is held")
    p.add_argument("--crf", type=int, nargs=2, default=[27, 41], help="quality of the H.264 and VP9 films")
    p.add_argument("--threads", type=int, default=4)
    a = p.parse_args()

    fdir = a.fields or os.path.splitext(a.run)[0] + "_fields"
    d = load(a.run, fdir)
    times, ks, az = d["t"], d["k_star"], d["a_zeta"]
    hs = h_scales(d["h"])
    L = d["side"]

    w = a.width
    h = int(round(w * 1.08 / 2)) * 2
    bg, fg, hi = "#0a0b10", "#e3e6ec", "#ffd84a"
    fig = plt.figure(figsize=(w / 100, h / 100), facecolor=bg)
    pw = 0.485
    ph = pw * w / h
    x0 = [0.01, 0.505]
    yp = 0.985 - 0.125 - ph
    ims, cbs = [], []
    for j, (cm, lim) in enumerate((("berlin", a.delta), ("vanimo", hs[0]))):
        ax = fig.add_axes([x0[j], yp, pw, ph])
        ax.set_axis_off()
        ims.append(ax.imshow(np.zeros((2, 2)), origin="lower", extent=(0, L, 0, L), cmap=cm, vmin=-lim, vmax=lim,
                             interpolation="nearest"))
        if j == 0:
            bar = L / 20 if ks is None else 2 * np.pi / ks
            ax.plot([0.04 * L, 0.04 * L + bar], [0.04 * L] * 2, color="white", lw=3, solid_capstyle="butt")
            ax.text(0.04 * L, 0.06 * L, "2π/k⋆", color="white", fontsize=17, ha="left", va="bottom")
    fig.text(x0[0] + pw / 2, yp + ph + 0.006, "density contrast δ", color=fg, fontsize=20, ha="center", va="bottom")
    fig.text(x0[1] + pw / 2, yp + ph + 0.006, "gravitational wave h$_{xy}^{TT}$", color=fg, fontsize=20,
             ha="center", va="bottom")
    clock = fig.text(0.5, 0.988, "", color=fg, fontsize=24, ha="center", va="top")
    sub = fig.text(0.5, 0.943, "", color=fg, fontsize=17, ha="center", va="top", alpha=0.85)
    cy = yp - 0.034
    cax = [fig.add_axes([x0[j] + 0.10, cy, pw - 0.20, 0.014]) for j in range(2)]
    for j in range(2):
        cb = fig.colorbar(ims[j], cax=cax[j], orientation="horizontal")
        cb.outline.set_visible(False)
        cax[j].tick_params(colors=fg, labelsize=15, length=0, pad=3)
        cbs.append(cb)
    cbs[0].set_ticks([-a.delta, 0, a.delta], labels=[f"−{a.delta:g}", "0", f"+{a.delta:g}"])

    def end_labels(c):
        lab = c.get_xticklabels()
        lab[0].set_ha("right")
        lab[-1].set_ha("left")
    end_labels(cax[0])
    hlabel = fig.text(x0[1] + pw / 2, cy - 0.036, "", color=fg, fontsize=15, ha="center", va="top")
    fig.text(x0[0] + pw / 2, cy - 0.036, "scale fixed · box side L = 2π (comoving)", color=fg, fontsize=15,
             ha="center", va="top", alpha=0.85)

    # spectrum
    sx = fig.add_axes([0.11, 0.062, 0.85, yp - 0.16], facecolor=bg)
    kk = d["k"] / ks
    sx.set_xscale("log")
    sx.set_yscale("log")
    sx.set_xlim(kk[0], kk[-1])
    sx.set_ylim(1e-3, 40)
    for s in sx.spines.values():
        s.set_color("#555a66")
    sx.tick_params(colors=fg, labelsize=14, which="both")
    sx.set_xlabel("wave number k/k⋆", color=fg, fontsize=15, labelpad=2)
    sx.set_ylabel("Ω$_{GW}$ / A$_ζ^2$", color=fg, fontsize=15, labelpad=2)
    old = [sx.plot([], [], color="#8fd3c7", lw=1, alpha=0.3)[0] for _ in range(len(d["st"]))]
    cur, = sx.plot([], [], color="#8fd3c7", lw=2.4)
    stext = sx.text(0.015, 0.95, "", transform=sx.transAxes, color=fg, fontsize=15, ha="left", va="top")

    def draw(i):
        t = times[i]
        ims[0].set_data(d["delta"][i])
        ims[1].set_data(d["h"][i])
        s = hs[i]
        ims[1].set_clim(-s, s)
        cbs[1].set_ticks([-s, 0, s], labels=["−" + sci(s), "0", "+" + sci(s)])
        end_labels(cax[1])
        stepped = i > 0 and any(hs[j] != hs[j - 1] for j in range(max(1, i - 2 * FPS // a.hold), i + 1))
        hlabel.set_text("scale steps down as the waves fade" if i > 0 else "scale follows the waves")
        hlabel.set_color(hi if stepped else fg)
        for c in cax[1].get_xticklabels():
            c.set_color(hi if stepped else fg)
        clock.set_text(f"k⋆τ = {ks * t:.1f}")
        sub.set_text(f"conformal time τ = {t:.2f} · scale factor a = {d['a'][i]:.0f}")
        done = np.nonzero(d["st"] <= t + 1e-9)[0]
        for j, ln in enumerate(old):
            if j in done[:-1]:
                ln.set_data(kk, d["om"][j] / az ** 2)
            else:
                ln.set_data([], [])
        last = done[-1]
        y = d["om"][last] / az ** 2
        cur.set_data(kk, y) if y.max() > 1e-3 else cur.set_data([], [])
        if y.max() > 1e-3:
            stext.set_text(f"wave spectrum at k⋆τ = {ks * d['st'][last]:.1f}: peak {y.max():.2f} at k/k⋆ = "
                           f"{kk[y.argmax()]:.2f}")
        else:
            stext.set_text(f"wave spectrum: next measured at k⋆τ = {ks * d['st'][last + 1]:.1f}")

    if a.stills:
        for t in a.stills:
            i = int(np.argmin(np.abs(times - t)))
            draw(i)
            fig.savefig(f"{a.out}_t{times[i]:.3f}.png", dpi=100, facecolor=bg)
        return

    draw(int(np.argmin(np.abs(times - a.at))))
    poster = a.out + "_poster.png"
    fig.savefig(poster, dpi=100, facecolor=bg)
    from PIL import Image
    Image.open(poster).convert("RGB").save(a.out + "_poster.webp", quality=85, method=6)

    tmp = tempfile.mkdtemp(prefix="film_frames_", dir=os.path.dirname(os.path.abspath(a.out)))
    try:
        tick = 0
        for i in range(len(times)):
            draw(i)
            first = os.path.join(tmp, f"{tick:05d}.png")
            fig.savefig(first, dpi=100, facecolor=bg)
            hold = a.hold_start if i < a.slow else a.hold
            if i == len(times) - 1:
                hold = int(round(a.hold_end * FPS))
            for j in range(1, hold):
                os.link(first, os.path.join(tmp, f"{tick + j:05d}.png"))
            tick += hold
        src = ["ffmpeg", "-y", "-loglevel", "error", "-framerate", str(FPS), "-i", os.path.join(tmp, "%05d.png"),
               "-an", "-pix_fmt", "yuv420p", "-threads", str(a.threads)]
        subprocess.run(src + ["-c:v", "libx264", "-preset", "slow", "-crf", str(a.crf[0]), "-movflags", "+faststart",
                              a.out + ".mp4"], check=True)
        subprocess.run(src + ["-c:v", "libvpx-vp9", "-crf", str(a.crf[1]), "-b:v", "0", "-row-mt", "1", a.out + ".webm"],
                       check=True)
    finally:
        shutil.rmtree(tmp)
    for ext in (".mp4", ".webm", "_poster.webp"):
        print(f"{a.out}{ext}: {os.path.getsize(a.out + ext) / 1e6:.2f} MB")
    steps = [f"{sci(hs[i])} from k⋆τ = {ks * times[i]:.1f}" for i in range(len(hs)) if i == 0 or hs[i] != hs[i - 1]]
    print(f"{len(times)} outputs, k⋆τ = {ks * times[0]:.2f} to {ks * times[-1]:.2f}, {tick / FPS:.1f} s;"
          f" h scale ±: {'; '.join(steps)}")


if __name__ == "__main__":
    main()
