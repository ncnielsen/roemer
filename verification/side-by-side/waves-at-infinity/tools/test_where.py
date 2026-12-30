"""where.py on made-up files with a known difference: python3 -B test_where.py (needs h5py)"""
import contextlib
import io
import os
import tempfile

import h5py
import numpy as np

import where

L, T = 10, np.arange(0, 61, 2.0)
N = (L + 1) ** 2
Q_REAL = ("Beta", "R", "DuR", "W")
rng = np.random.default_rng(1)
shape = {q: rng.normal(size=N) + 1j * rng.normal(size=N) for q in ("Beta", "R", "DuR", "W", "J", "DrJ", "H", "Q", "U", "news", "strain", "InertialTime")}
for q in Q_REAL:                                           # real quantities
    for l in range(L + 1):
        shape[q][l * (l + 1)] = shape[q][l * (l + 1)].real
        for m in range(1, l + 1):
            shape[q][l * (l + 1) - m] = (-1) ** m * np.conj(shape[q][l * (l + 1) + m])
two = lambda y: np.stack([y.real, y.imag], -1)
flat = lambda y: two(y).reshape(*y.shape[:-1], -1)


def wave(q, t):
    return np.cos(0.1 * t + len(q))[:, None] * shape[q]


def fields(q, t, x):
    return wave(q, t)[:, None, :] * (1 + x)[None, :, None]


def write(folder, bend):
    """bend(who, run, stage, quantity, values, t) puts the differences in"""
    t = np.arange(0, 61, 0.5)
    os.makedirs(folder)
    with h5py.File(f"{folder}/bondiR0030.h5", "w") as f:
        for q in ("Beta", "R", "DuR", "W", "J", "DrJ", "H", "Q", "U"):
            y = bend("theirs", "all", 1, q, wave(q, t), t)
            if q in Q_REAL:
                cols = [c for l in range(L + 1) for m in range(l + 1) for c in ([y[:, l * (l + 1) + m].real] + ([y[:, l * (l + 1) + m].imag] if m else []))]
                f[q + ".dat"] = np.c_[t, np.stack(cols, 1)]
            else:
                f[q + ".dat"] = np.c_[t, flat(y)]
    for run in where.RUNS:
        x = 1 + np.cos(np.linspace(0, np.pi, 6 if run == "radial" else 5))          # 1 - y from 2 to 0
        u = np.arange(0, 60, 0.7)
        os.makedirs(f"{folder}/theirs_{run}")
        with h5py.File(f"{folder}/theirs_{run}/CharacteristicExtractVolume.h5", "w") as f:
            data = {name: bend("theirs", run, 3, q, fields(q, T, x), T) for name, q in where.FIELDS.items()}
            time = T[:, None] * np.sqrt(4 * np.pi) * (np.arange(N) == 0) + 1e-2 * wave("InertialTime", T)
            for i in rng.permutation(len(T)):
                for sub, content in (("VolumeData", {n: flat(y[i]).ravel() for n, y in data.items()}), ("OneMinusY", {"OneMinusY": x}), ("InertialRetardedTime", {"InertialRetardedTime": flat(time[i])})):
                    g = f.create_group(f"CceVolumeData/{sub}.vol/ObservationId{i * 7919}")
                    g.attrs["observation_value"] = T[i]
                    for n, y in content.items():
                        g[n] = y
        with h5py.File(f"{folder}/theirs_{run}/CharacteristicExtractReduction.h5", "w") as f:
            for n in ("News", "Strain"):
                y = wave(n.lower(), u) * (np.arange(N) >= 4)
                f[f"SpectreR0030.cce/{n}"] = np.c_[u, flat(bend("theirs", run, 5, n.lower(), y, u))]
        with h5py.File(f"{folder}/ours_{run}_stages.h5", "w") as f:
            f["boundary/t"], f["fields/t"], f["fields/one_minus_y"], f["fields/InertialTime"] = t, T, x[::-1], two(time)
            for q in ("Beta", "R", "DuR", "W", "J", "DrJ", "H", "Q", "U"):
                f[f"boundary/{q}"] = two(bend("ours", run, 1, q, wave(q, t), t))
            for q in where.FIELDS.values():
                f[f"fields/{q}"] = two(bend("ours", run, 3, q, fields(q, T, x), T)[:, ::-1])
        with h5py.File(f"{folder}/ours_{run}.h5", "w") as f:
            for n in ("news", "strain"):
                f[f"{n}/u"], y = u, bend("ours", run, 5, n, wave(n, u), u)
                for l in range(2, L + 1):
                    for m in range(-l, l + 1):
                        f[f"{n}/l{l}m{m}_re"], f[f"{n}/l{l}m{m}_im"] = y[:, l * (l + 1) + m].real, y[:, l * (l + 1) + m].imag


def run(bend, drop=None):
    with tempfile.TemporaryDirectory() as d:
        write(f"{d}/x", bend)
        if drop:
            os.remove(f"{d}/x/{drop}")
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            code = where.main(f"{d}/x")
        return code, out.getvalue()


def add(y, t, start, mode, size):
    """an error in one mode from the time `start` on, at every radius"""
    y = y.copy()
    y[t >= start, ..., mode] += size * abs(y).max()
    return y


same = lambda who, r, stage, q, y, t: y
code, text = run(same)
assert code == 0 and text.count("nowhere") == 8 and "not resolved" in text, text


def fields_part(who, r, stage, q, y, t):
    if who == "theirs" and stage == 3 and q == "H":
        return add(y, t, 30, 22, 0.01)                      # l = 4
    if who == "theirs" and stage == 5:
        return add(y, t, 31, 7, 0.01)
    return y


code, text = run(fields_part)
print(text)
assert "ANSWER, ours against theirs beyond their own errors: FIRST at t = 30 in stage 3 fields, H, l = 4" in text
code, text = run(lambda who, r, stage, q, y, t: add(y, t, 10, 7, 0.01) if who == "ours" and (stage, q) == (1, "DrJ") else fields_part(who, r, stage, q, y, t))
assert "beyond their own errors: FIRST at t = 10 in stage 1 boundary, DrJ, l = 2" in text, text
code, text = run(lambda who, r, stage, q, y, t: y * 1.01 if who == "theirs" and stage == 3 and q == "J" else y)
assert "beyond their own errors: FIRST at t = 0 in stage 2 first hypersurface, J" in text, text


def restless(who, r, stage, q, y, t):                       # theirs moves by as much when its angular grid is made finer
    return add(y, t, 30, 22, 0.01 if r in ("base", "radial", "step") else 0.0) if who == "theirs" and stage == 3 and q == "H" else y


code, text = run(restless)
assert "not resolved" in text and "theirs against itself, finer: angular: FIRST at t = 30 in stage 3 fields, H, l = 4" in text and "ours against itself, finer: angular: nowhere" in text, text
assert "ours against theirs, any difference: FIRST at t = 30" in text
assert run(same, drop="ours_step.h5")[0] == 2
print("where.py finds what was put in")
