#!/usr/bin/env python3
"""The known binary by ../PLAN.md, section 5: judge.py CATALOGUE.npz OURS.h5 MEDIUM_FOLDER [COARSE_FOLDER]      (needs h5py)

CATALOGUE.npz: t and h_2_2 of the catalogue, as for orbiting-binary/blind-q2/tools/judge_q2_cce.py."""
import os, re, sys

import h5py
import numpy as np

M, DT, CUT, FADE = 1.01, 0.1, 0.05, 300
LO, HI = -150.0, 30.0
lin = lambda x, t, y: np.interp(x, t, y.real) + 1j * np.interp(x, t, y.imag)


def peak(t, y):
    m = np.where(t < t[0] + 100, 0, abs(y)); i = int(m.argmax()); s = abs(t - t[i]) <= 4
    c = np.polyfit(t[s] - t[i], abs(y)[s], 2)
    return t[i] - c[1] / (2 * c[0])


def news(t, psi, r):
    """minus the integral of Psi4 over time, in units of the total mass"""
    g = np.arange(max(20, r - 10), t[-1], DT)
    y, n = lin(g, t, psi), len(g)
    w = np.ones(n); w[:FADE] = np.sin(np.linspace(0, np.pi / 2, FADE)) ** 2; w[-FADE:] = w[:FADE][::-1]
    om = 2 * np.pi * np.fft.fftfreq(4 * n, DT)
    om = np.where(abs(om) < CUT, np.where(om < 0, -CUT, CUT), om)
    return g, np.fft.ifft(-np.fft.fft(y * w, 4 * n) / (1j * om))[:n]


def apart(a, b):
    """mismatch over the window, shift, phase; a and b are (time, news)"""
    ta, tb = peak(*a), peak(*b); g = np.arange(LO, HI + DT / 2, DT); A = lin(ta + g, *a); best = (9, 0, 0)
    if a[0][-1] < ta + HI or a[0][0] > ta + LO:
        raise SystemExit("the record does not cover the window")
    for s in np.arange(-5, 5.001, 0.025):
        B = lin(tb + g + s, *b); z = np.vdot(B, A) / np.linalg.norm(A) / np.linalg.norm(B); best = min(best, (1 - abs(z), s, np.angle(z)))
    return best


def catalogue(path):
    z = np.load(path); t = z["t"]; k = t > t[-1] - 900; t, h = t[k], z["h_2_2"][k]
    g = np.arange(t[0], t[-1], DT)
    return g, lin(g, t, np.gradient(h, t, edge_order=2))


def ours(path, r):
    with h5py.File(path) as f:
        s = f[min((k for k in f if re.fullmatch(r"waves(_\d+)?", k)), key=lambda k: int(k.split("_")[-1]) if "_" in k else -1)]      # the first has 48 rings
        return news(s["t"][:] / M, r * (s[f"r{r}_l2m2_re"][:] + 1j * s[f"r{r}_l2m2_im"][:]), r)


def theirs(folder, r):
    p = os.path.join(folder, f"wave_r{r:.2f}.txt")
    names = [re.sub(r"^\d+:", "", c) for c in open(p).readline().split()[1:]]
    d = np.loadtxt(p); _, i = np.unique(d[:, 1], return_index=True); d = d[i]; c = lambda m: d[:, names.index(f"l=2-m={m}-Re")] + 1j * d[:, names.index(f"l=2-m={m}-Im")]
    y = c(2); mid = len(y) // 2
    if np.unwrap(np.angle(y))[-40] > np.unwrap(np.angle(y))[mid]:      # the other sense of turning: the same wave is the conjugate of m = -2
        y = np.conj(c(-2))
    return news(d[:, 1] / M, y, r)


if __name__ == "__main__":
    cat, words = catalogue(sys.argv[1]), []
    for r in (70, 50):
        o, m = ours(sys.argv[2], r), theirs(sys.argv[3], r)
        O, a, x = apart(o, cat)[0], apart(m, cat)[0], apart(m, o)[0]
        s = apart(theirs(sys.argv[4], r), m)[0] if len(sys.argv) > 4 else np.nan
        w = "not decided" if not s <= O / 4 else "ours" if a <= 1e-3 else "the binary's" if a <= 1.25 * O and O <= 1.25 * a and x <= O / 4 else "not decided"
        words.append(w); print(f"r = {r}: against the catalogue: ours {O:.2e}, theirs {a:.2e}; the two codes {x:.2e}; their two grids {s:.2e} -> {w}")
    print("VERDICT:", words[0].upper() if words[0] == words[1] else "NOT DECIDED (the spheres differ)")
