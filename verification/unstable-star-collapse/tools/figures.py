#!/usr/bin/env python3
"""Figures for study 2 (unstable-star collapse and migration), as SVG for the website.

    python3 -I verification/unstable-star-collapse/tools/figures.py OUT_DIR

Reads the HDF5 outputs in results/ through the package's `h5dump` example (build it first:
`cargo build --release -p numerical-relativity --example h5dump`). Colours: the categorical slots 1-3 of the
dataviz reference palette (validated for colour-vision deficiency); every series is labelled directly.
"""
import os
import subprocess
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
RES = os.path.join(HERE, "..", "results")
H5DUMP = os.path.join(REPO, "target", "release", "examples", "h5dump")
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
INK, SOFT, GRID = "#1b2733", "#4a5866", "#d9e1e8"
M_STAR = 1.44759  # gravitational mass of the unstable star (tov_sequence)


def series(path, name):
    out = subprocess.run([H5DUMP, path, name], capture_output=True, text=True, check=True).stdout
    rows = [list(map(float, l.split(","))) for l in out.splitlines() if l and not l.startswith("#")]
    return list(zip(*rows)) if rows else []


def style(ax, xlabel, ylabel):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(SOFT)
    ax.tick_params(colors=SOFT, labelsize=9)
    ax.grid(True, color=GRID, linewidth=0.6)
    ax.set_axisbelow(True)
    ax.set_xlabel(xlabel, color=INK, fontsize=10)
    ax.set_ylabel(ylabel, color=INK, fontsize=10)


def label(ax, x, y, text, color, dx=4, dy=0, ha="left"):
    ax.annotate(text, (x, y), xytext=(dx, dy), textcoords="offset points", color=INK, fontsize=9, va="center", ha=ha)
    ax.plot([x], [y], "o", ms=4, color=color)


def migration(out):
    fig, ax = plt.subplots(figsize=(7.2, 3.4))
    for f, name, c in (("migration_h025.h5", "box half-width 12", ORANGE), ("migration_h025_box24.h5", "box half-width 24", BLUE)):
        t, rho = series(os.path.join(RES, f), "fluid")[:2]
        ax.plot(t, [r * 1e3 for r in rho], color=c, lw=1.6)
        # label each curve at its first maximum after the expansion (they end too close together)
        i = max((k for k in range(len(t)) if 150 < t[k] < 350), key=lambda k: rho[k])
        label(ax, t[i], rho[i] * 1e3, name, c, dx=6)
    ax.axhline(1.347, color=SOFT, lw=1, ls="--")
    ax.text(1005, 1.40, "stable star of the full rest mass", color=SOFT, fontsize=8, va="bottom", ha="right")
    ax.set_yscale("log")
    ticks = [0.2, 0.5, 1, 2, 5, 8]
    ax.set_yticks(ticks, [f"{v:g}" for v in ticks])
    ax.minorticks_off()
    ax.set_xlim(0, 1010)
    style(ax, "time (M☉)", "central density ρ_c (10⁻³)")
    ax.set_title("Central density of the migrating star", color=INK, fontsize=11, loc="left")
    fig.tight_layout()
    fig.savefig(os.path.join(out, "migration_rho_c.svg"))


def collapse(out):
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.2, 3.2))
    runs = (("collapse_vm0003_h025_box12.h5", "kick 0.003 (migrates)", AQUA),
            ("collapse_vm0006_h025_box12.h5", "kick 0.006", ORANGE),
            ("collapse_vm001_h025_box12.h5", "kick 0.010", BLUE))
    d = os.path.join(RES, "collapse_tests")
    for (f, name, c), dy in zip(runs, (0, 0, 0)):
        rows = series(os.path.join(d, f), "fluid")
        t, alpha = rows[0], rows[4]
        a1.plot(t, alpha, color=c, lw=1.6)
        # labels along the curves where they are apart: the migrating run at its end, the others mid-collapse
        at = {"0.003": (t[-1], -6, 9, "right"), "0.006": (66.0, 8, 0, "left"), "0.010": (46.0, -8, -6, "right")}
        key = next(k for k in at if k in name)
        tx, dx, dy, ha = at[key]
        i = min(range(len(t)), key=lambda k: abs(t[k] - tx))
        label(a1, t[i], alpha[i], name, c, dx=dx, dy=dy, ha=ha)
        h = series(os.path.join(d, f), "horizon")
        pts = [(ti, m) for ti, m in zip(h[0], h[1]) if m == m]
        if pts:
            a2.plot([p[0] for p in pts], [p[1] for p in pts], color=c, lw=1.6, marker="o", ms=3)
            label(a2, pts[-1][0], pts[-1][1], name, c)
    a1.set_xlim(0, 82)
    a1.set_ylim(0, 0.72)
    style(a1, "time (M☉)", "central lapse α_c")
    a1.set_title("Central lapse after an inward kick", color=INK, fontsize=10, loc="left")
    a2.axhline(M_STAR, color=SOFT, lw=1, ls="--")
    a2.text(66, M_STAR - 0.006, "mass of the star", color=SOFT, fontsize=8, va="top", ha="center")
    a2.set_xlim(52, 84)
    style(a2, "time (M☉)", "horizon mass M_irr (M☉)")
    a2.set_title("Mass of the apparent horizon", color=INK, fontsize=10, loc="left")
    fig.tight_layout()
    fig.savefig(os.path.join(out, "collapse.svg"))


if __name__ == "__main__":
    out = sys.argv[1] if len(sys.argv) > 1 else "."
    os.makedirs(out, exist_ok=True)
    migration(out)
    collapse(out)
    print("written:", ", ".join(sorted(f for f in os.listdir(out) if f.endswith(".svg"))))
