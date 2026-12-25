#!/usr/bin/env python3
"""The calculation of README.md: python3 reweight.py check|judge OLD.h5 ROEMER WORK      (ROEMER: the program; WORK: a folder for copies)"""
import math
import os
import re
import shutil
import subprocess
import sys

import h5py
import numpy as np

M, T_MAX, RADII, L = 1.01, 250.0, (30, 40, 50), 4
TUBES = {30: "cce_worldtube_6", 50: "cce_worldtube_7"}
OLD, NEW = (0.034142124654481264, 0.24592936249516212), (0.033572, 0.241387)
G = ("gxx", "gxy", "gxz", "gyy", "gyz", "gzz")
MODES = [(l, m) for l in range(2, L + 1) for m in range(-l, l + 1)]

nodes, weights = np.polynomial.legendre.leggauss(24)
TH, PH = (v.ravel() for v in np.meshgrid(np.arccos(nodes), 2 * np.pi * np.arange(48) / 48, indexing="ij"))
W = np.repeat(weights, 48) * 2 * np.pi / 48
ER = np.stack([np.sin(TH) * np.cos(PH), np.sin(TH) * np.sin(PH), np.cos(TH)])
ET = np.stack([np.cos(TH) * np.cos(PH), np.cos(TH) * np.sin(PH), -np.sin(TH)])
EP = np.stack([-np.sin(PH), np.cos(PH), 0 * PH])


def ylm(s, l, m):
    """Goldberg et al. 1967, as solver/src/analysis/psi4.rs."""
    f, c, n = math.factorial, np.cos(TH / 2), np.sin(TH / 2)
    total = 0
    for r in range(l - s + 1):
        p = 2 * r + s - m
        if 0 <= r + s - m <= l + s and 0 <= p <= 2 * l:
            total = total + (-1) ** (l - r - s) * math.comb(l - s, r) * math.comb(l + s, r + s - m) * n ** (2 * l - p) * c**p
    return (-1) ** m * math.sqrt(f(l + m) * f(l - m) * (2 * l + 1) / (4 * math.pi * f(l + s) * f(l - s))) * total * np.exp(1j * m * PH)


Y2 = np.array([ylm(-2, l, m) for l, m in MODES])


def full(g6):
    """[6, ...] to [..., 3, 3]"""
    a, b, c, d, e, f = g6
    return np.moveaxis(np.array([[a, b, c], [b, d, e], [c, e, f]]), (0, 1), (-2, -1))


def p_of(g):
    """p of README.md for the metric g[..., point, 3, 3]"""
    up = np.linalg.inv(g)
    of = lambda t, u, v: np.einsum("...nij,in,jn->...n", t, u, v)
    return (np.sqrt(of(up, ET, ET)) + 1 / np.sqrt(of(g, EP, EP)) + 1j * of(up, EP, ET) / np.sqrt(of(up, ET, ET))) / 2


def rstar(r):
    a = r * (1 + M / (2 * r)) ** 2
    return a + 2 * M * math.log(a / (2 * M) - 1)


def metric(h, r):
    """t and the metric [t, point, 3, 3] on the sphere r"""
    w = h[TUBES[r]]
    harmonics = [(l, m, ylm(0, l, m)) for l in range(17) for m in range(l + 1)]
    basis = np.array([(1 if m == 0 else 2) * y for _, m, y in harmonics])                       # a real function: twice the real part for m > 0
    parts = [(np.stack([w[f"{c}_l{l}m{m}_re"][:] + 1j * w[f"{c}_l{l}m{m}_im"][:] for l, m, _ in harmonics], 1) @ basis).real for c in G]
    return w["t"][:], full(np.array(parts))


def at(times, t, v):
    """v[t, ...] at `times`, on straight lines; the end values outside"""
    k = np.clip(np.searchsorted(t, times) - 1, 0, len(t) - 2)
    x = np.clip((times - t[k]) / (t[k + 1] - t[k]), 0, 1).reshape(-1, *[1] * (v.ndim - 1))
    return (1 - x) * v[k] + x * v[k + 1]


def between(times, t30, f30, t50, f50, retarded=True):
    """f = 1 + (a + b/r)/r at r = 40 from r = 30 and 50"""
    late = [rstar(r) - rstar(40) if retarded else 0 for r in (30, 50)]
    x = (1 / 40 - 1 / 30) / (1 / 50 - 1 / 30)
    return 1 + ((1 - x) * 30 * (at(times + late[0], t30, f30) - 1) + x * 50 * (at(times + late[1], t50, f50) - 1)) / 40


def read(h):
    w = h["waves"]
    return w["t"][:], {r: np.stack([w[f"r{r}_l{l}m{m}_re"][:] + 1j * w[f"r{r}_l{l}m{m}_im"][:] for l, m in MODES], 1) for r in RADII}


def analysed(old, work, program, name, modes=None):
    """E_rad and J_z,rad of a copy of the file, cut at T_MAX, by `roemer waves`; MODES None: the file as it is, with the solver's own correction."""
    path = f"{work}/{name}.h5"
    with h5py.File(old, "r") as h, h5py.File(path, "w") as out:
        for k, v in h.attrs.items():
            out.attrs[k] = v
        g = out.create_group("waves")
        for k, v in h["waves"].attrs.items():
            g.attrs[k] = v
        keep = h["waves"]["t"][:] <= T_MAX + 1e-9
        for k, d in h["waves"].items():
            v = d[:]
            if modes is not None and k != "t":
                r, l, m, part = re.fullmatch(r"r(\d+)_l(\d+)m(-?\d+)_(re|im)", k).groups()
                z = modes[int(r)][:, MODES.index((int(l), int(m)))]
                v = z.real if part == "re" else z.imag
            g.create_dataset(k, data=v[keep])
        if modes is not None:
            out.attrs["psi4_vectors"] = np.bytes_("orthonormal")
    done = subprocess.run([program, "waves", path, "--mass", str(M), "--order", "1"], capture_output=True, text=True)
    with open(f"{work}/{name}.txt", "w") as f:
        f.write(done.stdout + done.stderr)
    found = re.search(r"extrapolated \(order 1\): E_rad = (\S+), J_z,rad = (\S+)", done.stdout)
    if not found:
        sys.exit(f"{name}: {done.stdout}{done.stderr}")
    os.remove(path)
    return tuple(map(float, found.groups()))


def weighted(modes, factor, less=None):
    """The modes of factor[r][t, point] times (Psi4 less `less`)"""
    out = {}
    for r in RADII:
        psi = modes[r] @ Y2 - (0 if less is None else less[r])
        out[r] = (psi * factor[r] * W) @ Y2.conj().T
    return out


def show(name, v):
    share = [(v[i] - OLD[i]) / (NEW[i] - OLD[i]) for i in (0, 1)]
    print(f"  {name:52} E {v[0]:.6f} ({v[0] / NEW[0] - 1:+.2%} from 0.15, {share[0]:.0%} of the change)   J {v[1]:.6f} ({v[1] / NEW[1] - 1:+.2%}, {share[1]:.0%})", flush=True)


def check(old, program, work):
    good = []

    def say(name, ok, text):
        good.append(ok)
        print(f"{'passed' if ok else 'FAILED'}  {name}: {text}", flush=True)

    with h5py.File(old, "r") as h:
        t, modes = read(h)
    rng = np.random.default_rng(1)
    a = rng.normal(size=(200, 3, 3)) * 0.2 + np.eye(3)
    g = np.einsum("nki,nkj->nij", a, a)
    worst = 0.0
    for metric_ in g:
        n = rng.integers(len(TH))
        e_t, e_p, up = ET[:, n], EP[:, n], np.linalg.inv(metric_)
        th = up @ e_t / math.sqrt(e_t @ up @ e_t)                                               # as angular_vectors
        ph = e_p / math.sqrt(e_p @ metric_ @ e_p)
        m, new = (e_t + 1j * e_p) / math.sqrt(2), (th - 1j * ph) / math.sqrt(2)
        psi = complex(*rng.normal(size=2))
        x = psi * np.outer(m, m)                                                               # X with X m-bar m-bar = psi and nothing else
        p = p_of(np.broadcast_to(metric_, (len(TH), 3, 3)))[n]
        worst = max(worst, abs(new @ x @ new - p**2 * psi) / abs(psi))
    say("p^2 against the solver's vectors, 200 random metrics", worst < 1e-12, f"{worst:.1e}")
    one = {r: np.ones(1) for r in RADII}
    v = analysed(old, work, program, "same", weighted(modes, one))
    say("p = 1 gives the old values", max(abs(v[i] / OLD[i] - 1) for i in (0, 1)) < 1e-5, f"{v[0]:.6e}, {v[1]:.6e}")
    hole = {r: p_of(np.broadcast_to((1 + M / (2 * r)) ** 4 * np.eye(3), (2, len(TH), 3, 3))) ** 2 for r in (30, 50)}
    ends = np.array([0.0, 400.0])
    hole[40] = between(t, ends, hole[30], ends, hole[50])
    hole = {r: f if r == 40 else at(t, ends, f) for r, f in hole.items()}
    v, own = analysed(old, work, program, "hole", weighted(modes, hole)), analysed(old, work, program, "own")
    say("one hole's metric gives the solver's own correction", max(abs(v[i] / own[i] - 1) for i in (0, 1)) < 1e-3, f"{v[0]:.6e}, {v[1]:.6e}; its own {own[0]:.6e}, {own[1]:.6e}")
    if not all(good):
        sys.exit("a check failed: the next part is not done")


def judge(old, program, work):
    with h5py.File(old, "r") as h:
        t, modes = read(h)
        tubes = {r: metric(h, r) for r in TUBES}
    square = {r: p_of(g) ** 2 for r, (_, g) in tubes.items()}
    spheres = lambda f, retarded=True: {30: at(t, tubes[30][0], f[30]), 50: at(t, tubes[50][0], f[50]), 40: between(t, tubes[30][0], f[30], tubes[50][0], f[50], retarded)}
    main_ = spheres(square)
    v = analysed(old, work, program, "judged", weighted(modes, main_))
    print("The calculation that is judged")
    show("the measured metric", v)
    ok = [abs(v[i] / NEW[i] - 1) <= 0.01 and abs(v[i] - NEW[i]) < abs(NEW[i] - OLD[i]) / 2 for i in (0, 1)]
    print(f"  E_rad: {'passed' if ok[0] else 'MISSED'}; J_z,rad: {'passed' if ok[1] else 'MISSED'}: {'EXPLAINED' if all(ok) else 'NOT EXPLAINED'} (1 %, and nearer than half of the change)")
    print("Beside it, not judged")
    show("r = 40 at equal time", analysed(old, work, program, "equal_time", weighted(modes, spheres(square, False))))
    mean = {r: (f * W).sum(1, keepdims=True) / (4 * np.pi) for r, f in square.items()}
    show("the mean of p^2 over each sphere", analysed(old, work, program, "mean", weighted(modes, spheres(mean))))
    of = lambda g, u, v_: np.einsum("tnij,in,jn->tn", g, u, v_)
    # (M/R^3) gamma(m-bar, m-bar), of the size of the strain and so falling as 1/r^4: 1 + r^3 times it goes through `spheres`
    field = {r: 1 + M / (1 + M / (2 * r)) ** 6 * ((of(g, ET, ET) - of(g, EP, EP)) / 2 - 1j * of(g, ET, EP)) for r, (_, g) in tubes.items()}
    field = {r: (f - 1) / r**3 for r, f in spheres(field).items()}
    show("the holes' own field taken out first", analysed(old, work, program, "field", weighted(modes, main_, field)))
    area = {}
    for r, (_, g) in tubes.items():
        s = np.sqrt(np.maximum(of(g, ET, ET) * of(g, EP, EP) - of(g, ET, EP) ** 2, 0))
        area[r] = np.sqrt((s * W).sum(1) / (4 * np.pi))[:, None]                               # R/r
    ratio = {r: f.real / (1 + M / (2 * r)) ** 2 for r, f in spheres(area).items()}
    show("the measured areal radius in R psi as well", analysed(old, work, program, "areal", weighted(modes, {r: main_[r] * ratio[r] for r in RADII})))
    print("\nThe sphere's mean of p^-2 (the angular metric), and R/r, against one hole at rest")
    for r, (tt, _) in tubes.items():
        for when in (0, 50, 100, 150, 200, 225, 250):
            k = np.argmin(abs(tt - when))
            print(f"  r = {r}, t = {tt[k]:5g}: {1 / mean[r][k, 0].real:.5f} (one hole {(1 + M / (2 * r))**4:.5f});  R/r {area[r][k, 0]:.5f} ({(1 + M / (2 * r))**2:.5f})")


if __name__ == "__main__":
    what, old, program, work = sys.argv[1:]
    os.makedirs(work, exist_ok=True)
    {"check": check, "judge": judge}[what](old, program, work)
