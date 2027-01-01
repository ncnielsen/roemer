#!/usr/bin/env python3
"""The two codes' waveforms from one recorded sphere, by ../PLAN.md. compare.py FOLDER [FROM_TIME]      (needs h5py)

Nothing is aligned, shifted or filtered: both start on the same hypersurface with the same data, so the numbers must agree as they are."""
import os
import sys

import h5py
import numpy as np

folder, start = sys.argv[1], float(sys.argv[2]) if len(sys.argv) > 2 else 20.0
MODES = [(l, m) for l in range(2, 5) for m in range(-l, l + 1)]


def load(name):
    if name.startswith("T"):
        with h5py.File(f"{folder}/{name}/CharacteristicExtractReduction.h5") as f:
            g = f[next(k for k in f if k.startswith("Spectre"))]
            data = {q: g[n][:] for q, n in (("news", "News"), ("strain", "Strain"))}
        col = lambda q, l, m: data[q][:, 1 + 2 * (l * l + l + m)] + 1j * data[q][:, 2 + 2 * (l * l + l + m)]
        return data["news"][:, 0], {(q, *k): col(q, *k) for q in data for k in MODES}
    with h5py.File(f"{folder}/{name}.h5") as f:
        return f["news"]["u"][:], {(q, l, m): f[q][f"l{l}m{m}_re"][:] + 1j * f[q][f"l{l}m{m}_im"][:] for q in ("news", "strain") for l, m in MODES}


have = {n: load(n) for n in ("ours", "ours-fine", "ours-n", "T1", "T2", "T3", "T1n", "T2n") if os.path.exists(f"{folder}/{n}.done")}
end = min(t[-1] for t, _ in have.values()) - 1
g = np.arange(start, end, 0.2)
on = {n: {k: np.interp(g, t, y.real) + 1j * np.interp(g, t, y.imag) for k, y in d.items()} for n, (t, d) in have.items()}
print(f"from {start:g} to {end:.1f}")


def differ(a, b, q):
    """Largest difference over all modes l <= 4 and times, over the largest |(2,2)|; and in which mode."""
    top = abs(on[a][q, 2, 2]).max()
    return max((abs(on[a][q, *k] - on[b][q, *k]).max() / top, k) for k in MODES)


own = {"news": 0.0, "strain": 0.0}
for a, b, what in (("ours", "ours-fine", "our own error"), ("T1", "T2", "the other code's own error"), ("ours", "T1", "OURS AGAINST THEIRS"),
                   ("ours-fine", "T2", "OURS AGAINST THEIRS, both finer"), ("ours", "T3", "their own first hypersurface (not judged)")):
    if a not in on or b not in on:
        continue
    d = {q: differ(a, b, q) for q in own}
    gain = [on[x]["strain", 2, 0].real[-50:].mean() - on[x]["strain", 2, 0].real[:50].mean() for x in (a, b)]
    print(f"{what}: news {d['news'][0]:.2e} {d['news'][1]}, strain {d['strain'][0]:.2e} {d['strain'][1]}; growth of h20 {gain[0]:.5f} and {gain[1]:.5f} ({gain[0] / gain[1] - 1:+.2%})")
    if "own error" in what:
        own = {q: own[q] + d[q][0] for q in own}
    if "AGAINST" in what:
        out = [q for q in own if d[q][0] > 1e-3]
        if not out and abs(gain[0] / gain[1] - 1) <= 0.01:
            print("    inside the marks")
        elif out and all(d[q][0] < own[q] for q in out) and abs(gain[0] / gain[1] - 1) <= 0.01:
            print("    NOT JUDGED: outside a mark, but less than the two codes' own errors together")
        else:
            print("    OUTSIDE A MARK")
if {"ours-n", "T1n", "T2n"} <= set(on):      # LISTS.md, section 7
    for a, b in (("ours", "ours-n"), ("T1", "T1n"), ("T2", "T2n"), ("T1n", "T2n"), ("ours-n", "T1n"), ("ours-n", "T2n")):
        print(f"no angular filter: {a} against {b}: news {differ(a, b, 'news')[0]:.2e}, strain {differ(a, b, 'strain')[0]:.2e} {differ(a, b, 'strain')[1]}")
    own, apart = (differ(*x, "strain")[0] / differ(*y, "strain")[0] for x, y in ((("T1n", "T2n"), ("T1", "T2")), (("ours-n", "T2n"), ("ours", "T2"))))
    word = "the filter" if own <= 1 / 3 and apart <= 1 / 3 else "not the filter" if own >= 0.7 and apart >= 0.7 else "part of it"
    print(f"against itself {own:.2f}, against ours {apart:.2f} of the value with the filter: {word}")
for n in on:      # what is left of the strain (2,2) late: a slow part, or a frame
    y = on[n]["strain", 2, 2]
    print(f"{n}: strain (2,2) at the end {y[-1]:.5f}, mean of the last 20 {y[-100:].mean():.5f}, of all {y.mean():.5f}; largest {abs(y).max():.4f}")
