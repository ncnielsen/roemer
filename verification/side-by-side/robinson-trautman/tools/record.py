#!/usr/bin/env python3
"""The Robinson-Trautman wave on the sphere r = 15 as a record that the other code's converter reads: record.py A FOLDER [L_RECORD] [EVERY]     (needs h5py; under a minute)

Writes FOLDER/metricR0015.h5 ("metric modal": Cartesian metric, lapse, shift, their radial and time derivatives, as modes).
Also prints how much of the record lies in its highest modes, and what its sampling in time loses."""
import os
import sys

import h5py
import numpy as np

import rt

A, folder = float(sys.argv[1]), sys.argv[2]
L = int(sys.argv[3]) if len(sys.argv) > 3 else 24
every = float(sys.argv[4]) if len(sys.argv) > 4 else 0.01
BEFORE, END = 0.1, 2.7                                     # the record begins at t = -0.1: the runs start at 0, inside it
os.makedirs(folder, exist_ok=True)
wave = rt.Wave(A, -rt.RADIUS - 0.2, END - rt.RADIUS + 0.1)
# the metric is evaluated on a finer grid than the scalar's, so that its modes up to L are exact
fine = rt.Wave.__new__(rt.Wave)
fine.__dict__.update(wave.__dict__)
fine.sphere = rt.Sphere(32)
p, d, _ = rt.legendre(rt.L_SCALAR, fine.sphere.theta)
s, ph = np.sin(fine.sphere.theta), fine.sphere.phi
Y, Yt, Yp = [], [], []
for l in range(rt.L_SCALAR + 1):
    for m in range(-l, l + 1):
        a, f = abs(m), 1.0 if m == 0 else np.sqrt(2.0)
        t, dt_ = (np.cos(a * ph), -a * np.sin(a * ph)) if m >= 0 else (np.sin(a * ph), a * np.cos(a * ph))
        Y.append(f * p[l, a] * t), Yt.append(f * d[l, a] * t), Yp.append(f * p[l, a] / s * dt_)
fine.Y, fine.Yt, fine.Yp = (np.stack(q, 1) for q in (Y, Yt, Yp))
fine.rate = wave.rate
times = np.round(np.arange(-BEFORE, END + every / 2, every), 10)
PAIRS = [("xx", 1, 1), ("xy", 1, 2), ("xz", 1, 3), ("yy", 2, 2), ("yz", 2, 3), ("zz", 3, 3)]
names = [f"g{n}" for n, _, _ in PAIRS] + ["betax", "betay", "betaz", "alpha"]
modes = {q + n: np.empty((len(times), (L + 1) ** 2), complex) for q in ("", "dr_", "dt_") for n in names}


def adm(g, dg):
    """(gamma, beta^i, alpha) and their derivative along dg."""
    gam, low = g[:, 1:, 1:], g[:, 0, 1:]
    inv = np.linalg.inv(gam)
    beta = np.einsum("pij,pj->pi", inv, low)
    alpha = np.sqrt((beta * low).sum(1) - g[:, 0, 0])
    dgam, dlow = dg[:, 1:, 1:], dg[:, 0, 1:]
    dbeta = np.einsum("pij,pj->pi", inv, dlow - np.einsum("pij,pj->pi", dgam, beta))
    dalpha = ((dbeta * low).sum(1) + (beta * dlow).sum(1) - dg[:, 0, 0]) / (2 * alpha)
    return (gam, beta, alpha), (dgam, dbeta, dalpha)


for k, t in enumerate(times):
    g, dr, dt = fine.metric(t)
    base, r_part = adm(g, dr)
    _, t_part = adm(g, dt)
    names_now, fields = [], []
    for q, (gam, beta, alpha) in (("", base), ("dr_", r_part), ("dt_", t_part)):
        names_now += [q + n for n in names]
        fields += [gam[:, i - 1, j - 1] for _, i, j in PAIRS] + [beta[:, i] for i in range(3)] + [alpha]
    for n, y in zip(names_now, fine.sphere.modes(np.array(fields), L)):
        modes[n][k] = y
THEIRS = {**{f"g{n}": f"g{n}" for n, _, _ in PAIRS}, **{f"beta{x}": f"Shift{x}" for x in "xyz"}, "alpha": "Lapse"}
legend = ["time"] + [f"{c}({l},{m})" for l in range(L + 1) for m in range(-l, l + 1) for c in ("Re", "Im")]
with h5py.File(f"{folder}/metricR0015.h5", "w") as o:
    for ours, theirs in THEIRS.items():
        for q, start in (("", ""), ("dr_", "Dr"), ("dt_", "Dt")):
            y = modes[q + ours]
            table = np.c_[times, np.stack([y.real, y.imag], 2).reshape(len(times), -1)]
            d = o.create_dataset(f"{start}{theirs}.dat", data=table, maxshape=(None, table.shape[1]), chunks=(4, table.shape[1]))
            d.attrs.create("Legend", np.array(legend, dtype=object), dtype=h5py.string_dtype("ascii"))
size = max(abs(y[:, 4:]).max() for n, y in modes.items() if n[:2] not in ("dr", "dt"))
tail = max(abs(y[:, (L - 1) ** 2:]).max() for y in modes.values())
print(f"A = {A}: {len(times)} times, l to {L}; largest mode with l >= 2: {size:.2e}; largest in the two highest l: {tail:.1e}")
half = max(abs(np.array([(y[k - 5] + y[k + 5]) * (3 / 256) - (y[k - 3] + y[k + 3]) * (25 / 256) + (y[k - 1] + y[k + 1]) * (150 / 256) - y[k] for k in range(5, len(times) - 5)])).max()
           for n, y in modes.items() if n[:2] not in ("dr", "dt"))
print(f"reading a time between two samples from its six neighbours, at twice the spacing: wrong by at most {half:.1e}")
