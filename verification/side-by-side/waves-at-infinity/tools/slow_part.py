#!/usr/bin/env python3
"""Is the growth of h20 the integral of the same program's news? By ../LISTS.md, section 9. slow_part.py FOLDER     (needs h5py)"""
import sys

import numpy as np

sys.argv = [sys.argv[0], sys.argv[1]]
import contextlib
import io

with contextlib.redirect_stdout(io.StringIO()):
    from compare import have      # the same reader of both programs' files

U1 = 20.0


def whole(t, y):
    """The integral from the first time, by the trapezium rule on the program's own times."""
    return np.concatenate([[0], np.cumsum(0.5 * (y[1:] + y[:-1]) * np.diff(t))])


end = min(t[-1] for t, _ in have.values()) - 1
g = np.arange(U1, end, 0.2)
at = lambda t, y: np.interp(g, t, y.real) + 1j * np.interp(g, t, y.imag)
curve = {}
for n, (t, d) in have.items():
    top = abs(at(t, d["strain", 2, 2])).max()
    # the factor between the two conventions is read from the (2,2) and has to be a plain number
    s, w = at(t, d["strain", 2, 2]), at(t, whole(t, d["news", 2, 2]))
    s, w = s - s.mean(), w - w.mean()
    k = np.vdot(w, s) / np.vdot(w, w)
    out = f"{n}: factor {k.real:+.5f}{k.imag:+.5f}i; control (2,2) apart by {abs(s - round(k.real) * w).max() / top:.1e}"
    for m in ((2, 0), (4, 0)):
        h, i = at(t, d["strain", *m]).real, (round(k.real) * at(t, whole(t, d["news", *m]))).real
        grow = lambda y: y[-50:].mean() - y[:50].mean()
        out += f"; h{m[0]}0 grows {grow(h):.6f}, its news gives {grow(i):.6f}"
        curve[n, m] = h, i
    print(out)
for a, b in (("ours", "T1"), ("ours-fine", "T2")):
    if a not in have or b not in have:
        continue
    for m in ((2, 0), (4, 0)):
        d, i = (curve[a, m][j] - curve[b, m][j] for j in (0, 1))
        print(f"{a} minus {b}, h{m[0]}0 in 10^-5, from u = 20:", " ".join(f"{u}:{1e5 * (d[j] - d[0]):.1f}/{1e5 * (i[j] - i[0]):.1f}" for u in range(30, int(end), 20) for j in [np.searchsorted(g, u)]))
print("h20 itself in 10^-3 from u = 20:", " ".join(f"{u}:{1e3 * (curve['ours', (2, 0)][0][j] - curve['ours', (2, 0)][0][0]):.2f}" for u in range(30, int(end), 20) for j in [np.searchsorted(g, u)]))
