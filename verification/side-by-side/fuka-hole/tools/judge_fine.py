#!/usr/bin/env python3
"""The rules of ../PLAN.md, section 12: judge_fine.py symmetry S.txt B2.txt | early E2.txt | end E2.txt   (tables of read.py)"""
import sys
import numpy as np

HALF = 1.10 / 2          # half of R2's g (section 6, row 1)
LOW = np.log(1.25)       # section 6, row 2


def mean(d, a, b): return np.exp(np.log(d[(d[:, 0] >= a) & (d[:, 0] <= b), 1]).mean())


def symmetry(s, b):
    n = len(s); assert n >= 8 and abs(s[:, 0] - b[:n, 0]).max() < 1e-9 and np.isfinite(s[:, [1, 3, 4]]).all()
    q = {k: abs(s[:, c] / b[:n, c] - 1).max() for k, c in (("H_rms", 1), ("M_irr", 3), ("J", 4))}; ok = q["H_rms"] <= 1e-4 and q["M_irr"] <= 1e-5 and q["J"] <= 1e-5
    return ("the mirror symmetry changes nothing: E2 with it" if ok else "MISSED: E2 in full"), q


def early(d):
    assert d[-1, 0] >= 349 and np.isfinite(d[:, 1]).all(); base = mean(d, 200, 250); w = d[(d[:, 0] >= 300) & (d[:, 0] <= 350), 1]; g = np.log(mean(d, 300, 350) / base); top = w.max() / base
    return ("STOP: no rise on the fine grid" if g < LOW / 2 and top < 1.25 else "STOP: the rise is there on the fine grid" if g >= HALF else "GO ON to the end"), {"g350": g, "largest / mean": top}


def end(d):
    assert d[-1, 0] >= 399 and np.isfinite(d[:, 1]).all(); g = np.log(mean(d, 350, 400) / mean(d, 200, 250))
    return ("no rise on the fine grid" if g < LOW else "the rise is there on the fine grid" if g >= HALF else "between the marks"), {"g": g}


if __name__ == "__main__":
    word, q = {"symmetry": symmetry, "early": early, "end": end}[sys.argv[1]](*(np.loadtxt(p) for p in sys.argv[2:]))
    print(word, "|", *(f"{k} {v:.4g}" for k, v in q.items()))
