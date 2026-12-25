#!/usr/bin/env python3
"""The tables of the methods in time, against the conditions for their order: python3 test_name_parts.py"""
import random

import numpy as np

import name_parts as np_
import try_parts


def sums(table):
    """The eight sums of a table that belong to orders 1 to 4, less what the exact solution has: 1, 1, 2 and 4 of them."""
    *rows, b = table
    n = len(b)
    a = np.zeros((n, n))
    for i, r in enumerate(rows):
        a[i + 1, :len(r)] = r
    b, c = np.array(b), a.sum(1)
    return np.array([b.sum() - 1, b @ c - 1 / 2, b @ c**2 - 1 / 3, b @ a @ c - 1 / 6, b @ c**3 - 1 / 4, b @ (c * (a @ c)) - 1 / 8, b @ a @ c**2 - 1 / 12, b @ a @ a @ c - 1 / 24])


FIRST = {"rk2": (2, 4), "rk3": (4, 8)}                             # where the sums of the first order that is missed stand
assert abs(sums(np_.CLASSICAL)).max() < 1e-15
for n, t in np_.FORMS.items():
    lo, hi = FIRST[np_.kind(n)]
    assert abs(sums(t)[:lo]).max() < 1e-15 and abs(sums(t)[lo:hi]).max() > 1e-3, n
rng = random.Random(3)
for name, basis in np_.FREE.items():
    lo, hi = FIRST[np_.kind(name)]
    m = np.stack([sums(np_.FORMS[f])[lo:hi] for f in basis], 1)
    assert np.linalg.matrix_rank(m) == hi - lo, name               # so a mixture reaches every method of that order
    for _ in range(50):
        t = try_parts.unlisted(rng, int(name[2]))
        assert abs(sums(t)[:lo]).max() < 1e-13
        w = np.linalg.solve(m, sums(t)[lo:hi])
        mixed = sums(np_.mixture(dict(zip(basis, w))))
        assert abs(mixed[:hi] - sums(t)[:hi]).max() < 1e-11
    print(f"{name}: the mixture has the same first error as 50 drawn methods; condition {np.linalg.cond(m):.0f}, largest weight of the last {abs(w).max():.2g}")
print("the tables are of their orders")
