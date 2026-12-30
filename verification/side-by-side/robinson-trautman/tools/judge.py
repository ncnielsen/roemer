#!/usr/bin/env python3
"""The other code against the exact Robinson-Trautman wave, and beside ours, by ../PLAN.md, section 8: judge.py FOLDER     (needs h5py; python3 -B)

FOLDER holds a<A>/l<L>[_half]/CharacteristicExtractReduction.h5. Nothing is aligned, shifted or fitted.
Ends with 0 if the answer is there, 2 if a run is missing (no verdict)."""
import os
import sys

import numpy as np

import rt

END, LEVELS, FLOOR = 2.4, (8, 12, 16), 1e-9
ALLOWED = {"0.01": (1e-8, 1e-5), "0.1": (1e-6, 1e-5)}           # news, strain: check 10, criteria 10a and 10b, unchanged

# ours at l = 8, 12, 16: ../../../new-checks-0.16b/results/check10/verdict.txt
OURS = {"0.01": (1.76e-9, 2.80e-9, 6.39e-9), "0.1": (3.61e-6, 1.37e-7, 1.57e-9)}


def load(path, l_max):
    """(times, news, strain), modes l = 2..l_max in the order m = -l..l."""
    import h5py
    modes = [(l, m) for l in range(2, l_max + 1) for m in range(-l, l + 1)]
    with h5py.File(path) as f:
        g = f[next(k for k in f if k.startswith("Spectre"))]
        t = g["News"][:, 0]
        return t, *(np.stack([g[q][:, 1 + 2 * (l * l + l + m)] + 1j * g[q][:, 2 + 2 * (l * l + l + m)] for l, m in modes], 1) for q in ("News", "Strain"))


def error(wave, data, l_max):
    """(news, strain, (l of the worst news mode, its time)): largest error over modes l = 2..l_max-2 and times 0..END, over the largest exact mode."""
    t, *found = data
    k = (t >= 0) & (t <= END)
    if t[-1] < END or k.sum() < 20:
        return None
    exact = wave.at_infinity(t[k], l_max - 2, -rt.RADIUS, shift=rt.RADIUS)
    out = []
    for a, b in zip(found, exact):
        d = abs(a[k][:, :b.shape[1]] - b)
        out.append(d.max() / abs(b).max() if np.isfinite(d).all() else np.inf)
        if len(out) == 1:
            i, j = np.unravel_index(np.argmax(d), d.shape)
            where = int(np.sqrt(j + 4)), float(t[k][i])
    return out[0], out[1], where


def answers(e, a):
    """The criteria of check 10 for one code and size; e[L] = (news, strain, ...)."""
    out = [(f"10a news at l = 16: {e[16][0]:.1e}, allowed {ALLOWED[a][0]:.0e}", e[16][0] <= ALLOWED[a][0]),
           (f"10b strain at l = 16: {e[16][1]:.1e}, allowed {ALLOWED[a][1]:.0e}", e[16][1] <= ALLOWED[a][1])]
    for lo, hi in ((8, 12), (12, 16)):
        fall = e[lo][0] / max(e[hi][0], 1e-300)
        out.append((f"10c news from l = {lo} to {hi}: falls {fall:.3g} times{' (below 1e-9)' if e[hi][0] <= FLOOR else ''}", bool(fall >= 10 or e[hi][0] <= FLOOR)))
    return out


def word(ours, theirs):
    """What the pair at A = 0.01 says about criterion 10c: ours, theirs = the errors of the news at l = 8, 12, 16."""
    def falls(e):
        return all(b <= FLOOR or a / b >= 10 for a, b in zip(e, e[1:]))
    if not all(np.isfinite([*ours, *theirs])):
        return "no answer: a run is not finite"
    o, t = falls(ours), falls(theirs)
    if o and t:
        return "both fall"
    if o:
        return "only theirs misses"
    if t:
        return "ours alone: their error falls, ours does not"
    r = max(max(a / b, b / a) for a, b in zip(ours[1:], theirs[1:]))
    return f"alike: neither falls, and the errors at l = 12 and 16 are within a factor {r:.2g}" if r <= 5 else f"both miss, but not alike: the errors differ by up to a factor {r:.2g}"


def main(folder):
    missing, news = [], {}
    for a in ("0.01", "0.1"):
        wave, e = rt.Wave(float(a), -rt.RADIUS - 0.2, -rt.RADIUS + END + 0.5), {}
        for tag in [f"l{L}" for L in LEVELS] + ["l16_half"]:
            p, L = f"{folder}/a{a}/{tag}/CharacteristicExtractReduction.h5", int(tag[1:].split("_")[0])
            r = error(wave, load(p, L - 2), L) if os.path.exists(p) else None
            if r is None:
                missing.append(p)
                continue
            e["half" if "half" in tag else L] = r
            print(f"A = {a} {tag}: news {r[0]:.2e} (l = {r[2][0]}, t = {r[2][1]:.2f}), strain {r[1]:.2e}" + ("" if "half" in tag else f"; ours, news {OURS[a][LEVELS.index(L)]:.2e}"))
        if all(L in e for L in LEVELS):
            for text, ok in answers(e, a):
                print(f"  {'met   ' if ok else 'MISSED'} {text}")
            news[a] = [e[L][0] for L in LEVELS]
            if "half" in e:
                c = abs(e["half"][0] - e[16][0]) / e[16][0]
                print(f"  half the time step at l = 16 changes the error of the news by {c:.0%}: {'the step does not decide' if c <= 0.5 else 'THE STEP DECIDES: no answer until it is smaller'}")
                if c > 0.5:
                    news.pop(a)
    if "0.01" in news:
        print("ANSWER, A = 0.01:", word(OURS["0.01"], news["0.01"]))
    for p in missing:
        print("not there, or too short:", p)
    return 0 if "0.01" in news and not missing else 2


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
