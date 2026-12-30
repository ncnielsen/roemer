"""Where the two codes part, by ../PLAN_r30.md: where.py FOLDER     (needs h5py)

FOLDER holds, for RUN = base, angular, radial, step:
  theirs_RUN/CharacteristicExtractVolume.h5, CharacteristicExtractReduction.h5 and one bondiR<radius>.h5 for all;
  ours_RUN_stages.h5 (layout below) and ours_RUN.h5 (`roemer cce --out`).
Layout of our stages file, all modes from l = 0, index l(l + 1) + m, complex numbers as a last axis (re, im):
  boundary/t [time], boundary/{Beta, R, DuR, W, J, DrJ, H, Q, U} [time, mode, 2]
  fields/t [time], fields/one_minus_y [radial], fields/{J, Beta, Q, U, W, H} [time, radial, mode, 2], fields/InertialTime [time, mode, 2]
Ends with 0 if there is an answer, 2 if a file is missing."""
import glob
import os
import re
import sys

import numpy as np

RUNS = ("base", "angular", "radial", "step")
STAGES = ("1 boundary", "2 first hypersurface", "3 fields", "4 at infinity, grid time", "5 at infinity, inertial time")
PART, CLEAR, L_TOP = 1e-3, 3.0, 8
FIELDS = {"J": "J", "BondiBeta": "Beta", "Q": "Q", "U": "U", "W": "W", "H": "H"}
KEEP = [l * (l + 1) + m for l in range(L_TOP + 1) for m in range(-l, l + 1)]


def degree(i):
    return int(np.sqrt(KEEP[i]))


def full(y):
    """Modes of a real quantity, kept for m >= 0 only and without the imaginary part of m = 0, as all complex modes."""
    L = int(round(np.sqrt(y.shape[1]))) - 1
    out, c = np.zeros((len(y), (L + 1) ** 2), complex), 0
    for l in range(L + 1):
        for m in range(l + 1):
            v = y[:, c] + (1j * y[:, c + 1] if m else 0)
            c += 2 if m else 1
            out[:, l * (l + 1) + m] = v
            out[:, l * (l + 1) - m] = (-1) ** m * np.conj(v)
    return out


def pairs(y):
    return y[..., ::2] + 1j * y[..., 1::2]


def boundary_of_theirs(path):
    import h5py
    out = {}
    with h5py.File(path) as f:
        for q in ("Beta", "R", "DuR", "W", "J", "DrJ", "H", "Q", "U"):
            d = f[q + ".dat"][()]
            out["1 boundary", q] = d[:, 0], (full(d[:, 1:]) if q in ("Beta", "R", "DuR", "W") else pairs(d[:, 1:]))[:, KEEP]
    return out


def split(t, fields, inertial):
    """{(stage, quantity): (t, values [time, ...])} from fields [time, radial, mode], radial from the sphere (1 - y = 2) to infinity (0)"""
    out = {("2 first hypersurface", "J"): (t[:1], fields["J"][:1])}
    for q, y in fields.items():
        out["3 fields", q] = t, y[:, :-1]
        out["4 at infinity, grid time", q] = t, y[:, -1]
    out["4 at infinity, grid time", "inertial time"] = t, inertial - t[:, None] * (np.array(KEEP) == 0) * np.sqrt(4 * np.pi)
    return out


def last_stage(u, news, strain):
    """on whole times, as the two codes write at different ones"""
    from scipy.interpolate import CubicSpline
    g = np.arange(np.ceil(u[0]), np.floor(u[-1]) + 0.5)
    return {("5 at infinity, inertial time", n): (g, CubicSpline(u, y)(g)) for n, y in (("news", news), ("strain", strain))}


def theirs(folder, run):
    import h5py
    out = boundary_of_theirs(glob.glob(f"{folder}/bondiR*.h5")[0])
    with h5py.File(f"{folder}/theirs_{run}/CharacteristicExtractVolume.h5") as f:
        g = f["CceVolumeData"]

        def slices(name):
            s = sorted((float(o.attrs["observation_value"]), k) for k, o in g[name + ".vol"].items() if k.startswith("ObservationId"))
            return np.array([t for t, _ in s]), [g[name + ".vol"][k] for _, k in s]
        t, all_fields = slices("VolumeData")
        x = slices("OneMinusY")[1][0]["OneMinusY"][()]
        order, n = np.argsort(-x), len(x)
        fields = {q: np.stack([pairs(o[name][()]).reshape(n, -1)[order][:, KEEP] for o in all_fields]) for name, q in FIELDS.items()}
        inertial = np.stack([pairs(o["InertialRetardedTime"][()])[KEEP] for o in slices("InertialRetardedTime")[1]])
    out |= split(t, fields, inertial)
    with h5py.File(f"{folder}/theirs_{run}/CharacteristicExtractReduction.h5") as f:
        g = f[next(k for k in f if k.startswith("Spectre"))]
        d = {n: g[n][()] for n in ("News", "Strain")}
    return out | last_stage(d["News"][:, 0], *(pairs(d[n][:, 1:])[:, KEEP] for n in ("News", "Strain")))


def ours(folder, run):
    import h5py
    c = lambda y: y[..., 0] + 1j * y[..., 1]
    with h5py.File(f"{folder}/ours_{run}_stages.h5") as f:
        b, g = f["boundary"], f["fields"]
        out = {("1 boundary", q): (b["t"][()], c(b[q][()])[:, KEEP]) for q in ("Beta", "R", "DuR", "W", "J", "DrJ", "H", "Q", "U")}
        order = np.argsort(-g["one_minus_y"][()])
        out |= split(g["t"][()], {q: c(g[q][()])[:, order][:, :, KEEP] for q in FIELDS.values()}, c(g["InertialTime"][()])[:, KEEP])
    with h5py.File(f"{folder}/ours_{run}.h5") as f:
        d = {n: np.zeros((len(f["news"]["u"]), len(KEEP)), complex) for n in ("news", "strain")}
        for n in d:
            for i, k in enumerate(KEEP):
                l = int(np.sqrt(k))
                if l >= 2:
                    d[n][:, i] = f[n][f"l{l}m{k - l * (l + 1)}_re"][()] + 1j * f[n][f"l{l}m{k - l * (l + 1)}_im"][()]
        u = f["news"]["u"][()]
    return out | last_stage(u, d["news"], d["strain"])


def differ(a, b, key):
    """(times, largest difference over radii and modes at each time, its l), relative to the largest value of `a` in all modes and times; l = 0 and 1 of the last stage are zero in both"""
    (t, x), (s, y) = a[key], b[key]
    same = [(i, j) for i, j in zip(range(len(t)), np.searchsorted(s, t - 1e-6)) if j < len(s) and abs(s[j] - t[i]) < 1e-6]
    i, j = np.array(same).T
    x, y = x[i], y[j]
    if x.ndim == 3 and x.shape[1] != y.shape[1]:
        return t[i], None, None                                     # another radial grid: compared at the other stages only
    d = abs(x - y).reshape(len(x), -1, len(KEEP)).max(1) / max(abs(x).max(), 1e-300)
    return t[i], d.max(1), np.array([degree(k) for k in d.argmax(1)])


def parting(a, b, noise=None):
    """[(time, stage, quantity, l)]: where the difference first exceeds PART, and CLEAR times the codes' own differences up to then, for each stage and quantity"""
    out = []
    for key in a:
        t, d, l = differ(a, b, key)
        if d is None:
            continue
        limit = np.full(len(t), PART)
        for p, q in noise or ():
            s, e, _ = differ(p, q, key)
            if e is not None:
                limit = np.maximum(limit, CLEAR * np.interp(t, s, np.maximum.accumulate(e)))
        over = np.flatnonzero(~(d <= limit))
        if len(over):
            out.append((float(t[over[0]]), *key, int(l[over[0]])))
    return sorted(out)


def first(found):
    """The earliest stage among those that part within 2M of the first."""
    return min((f for f in found if f[0] <= found[0][0] + 2), key=lambda f: (f[1], f[0]))


def tell(name, found):
    if not found:
        print(f"{name}: nowhere")
        return
    t, stage, q, l = first(found)
    print(f"{name}: FIRST at t = {t:g} in stage {stage}, {q}, l = {l}; all: " + "; ".join(f"{s} {k} from {u:g} (l = {m})" for u, s, k, m in found))


def main(folder):
    need = [p for r in RUNS for p in (f"theirs_{r}/CharacteristicExtractVolume.h5", f"theirs_{r}/CharacteristicExtractReduction.h5", f"ours_{r}_stages.h5", f"ours_{r}.h5")]
    missing = [p for p in need if not os.path.exists(f"{folder}/{p}")] + ([] if glob.glob(f"{folder}/bondiR*.h5") else ["bondiR*.h5"])
    if missing:
        print("not there:", ", ".join(missing))
        return 2
    A, B = {r: ours(folder, r) for r in RUNS}, {r: theirs(folder, r) for r in RUNS}
    for who, X in (("ours", A), ("theirs", B)):
        for r in RUNS[1:]:
            tell(f"{who} against itself, finer: {r}", parting(X["base"], X[r]))
    tell("ours against theirs, any difference", parting(A["base"], B["base"]))
    clear = parting(A["base"], B["base"], [(X["base"], X[r]) for X in (A, B) for r in RUNS[1:]])
    tell("ANSWER, ours against theirs beyond their own errors", clear)
    if not clear:
        print("  not resolved: the codes differ by no more than each differs from itself; the lines above say which one, from when and in which stage")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
