#!/usr/bin/env python3
"""Reads the runs of ../PLAN.md by its rules; committed before any of them.

    read_far.py waves ROEMER SXS_H22.txt RUN.h5 ...     mismatch of Ψ₄ (2,2) with the catalogue, the published formula from each sphere alone
    read_far.py infinity CCE.h5 ...                     energy of the news by l, over the whole record and from 110 before the peak on
    read_far.py apart ROEMER A.h5 B.h5                  the (2,2) wave of two runs against each other, sphere by sphere
"""
import os, re, shutil, subprocess, sys, tempfile
import h5py, numpy as np

M = 1.010
TOOL = os.path.join(os.path.dirname(os.path.abspath(__file__)), *[".."] * 4, "benchmarks", "tools", "compare_catalogue.py")
number = lambda k: int(k.split("_")[-1]) if k.split("_")[-1].isdigit() else -1
series = lambda f: sorted((k for k in f if re.fullmatch(r"waves(_\d+)?", k)), key=number)      # the first has 48 rings, the second 12
radii = lambda s: sorted({float(re.match(r"r([\d.]+)_", c)[1]) for c in s if c != "t"})


def formula(run, roemer, name, r):
    """the program's wave at infinity from this sphere of this series: the text of the catalogue's tool needs it as a file"""
    out = tempfile.mkdtemp()
    part, waves = os.path.join(out, "part.h5"), os.path.join(out, "waves.csv")
    with h5py.File(run) as f, h5py.File(part, "w") as g:
        for k, v in f.attrs.items():
            g.attrs[k] = v
        f.copy(name, g, "waves")
        for c in [c for c in g["waves"] if c != "t" and float(re.match(r"r([\d.]+)_", c)[1]) != r]:
            del g["waves"][c]
        names = g["waves"].attrs["columns"].decode().split(",")
        g["waves"].attrs["columns"] = np.bytes_(",".join(c for c in names if c in g["waves"]))
    subprocess.run([roemer, "waves", part, "--mass", str(M), "--method", "formula", "--out", waves], capture_output=True, check=True)
    return out, waves


def waves(roemer, sxs, runs):
    for run in runs:
        with h5py.File(run) as f:
            every = [(k, radii(f[k])) for k in series(f)]
        for (k, rs), rings in zip(every, ("48 rings", "12 rings")):
            got = []
            for r in rs:
                d, w = formula(run, roemer, k, r)
                text = subprocess.run([sys.executable, TOOL, w, sxs, "--mass", str(M)], capture_output=True, text=True, check=True).stdout
                got.append(float(re.search(r"^Psi4: .*mismatch over \[[^]]*\] M: ([\d.e+-]+)", text, re.M)[1]))
                shutil.rmtree(d)
            print(f"{os.path.basename(run)} {rings}: " + ", ".join(f"r = {r:g}: {x:.2e}" for r, x in zip(rs, got)))


def infinity(files):
    for p in files:
        with h5py.File(p) as f:
            g = f["news"]
            u = g["u" if "u" in g else "t"][:]
            n = {(l, m): g[f"l{l}m{m}_re"][:] + 1j * g[f"l{l}m{m}_im"][:] for l in range(2, 9) for m in range(-l, l + 1)}
        pk = u[np.argmax(np.where(u > 100, abs(n[2, 2]), 0))]
        for what, w in (("whole record", u >= 0), ("from 110 before the peak", u >= pk - 110)):
            e = [np.trapezoid(sum(abs(n[l, m][w]) ** 2 for m in range(-l, l + 1)), u[w]) / (16 * np.pi) for l in range(2, 9)]
            print(f"{os.path.basename(p)}, {what}: l = 2 to 4: {sum(e[:3]):.5f}; " + ", ".join(f"l{l} {x:.2e}" for l, x in zip(range(2, 9), e)))


def apart(roemer, a, b):
    with h5py.File(a) as f, h5py.File(b) as g:
        s, z = f[series(f)[0]], g[series(g)[0]]
        t = np.arange(100.0, min(s["t"][-1], z["t"][-1]), 0.5)
        for r in sorted(set(radii(s)) & set(radii(z))):
            get = lambda q: sum(c * np.interp(t, q["t"][:], q[f"r{r:g}_l2m2_{p}"][:]) for c, p in ((1, "re"), (1j, "im")))
            x, y = get(s), get(z)
            print(f"r = {r:g}: mismatch without any shift {1 - abs(np.vdot(x, y)) / np.linalg.norm(x) / np.linalg.norm(y):.1e}, largest difference {abs(x - y).max() / abs(x).max():.1e} of the peak")


if __name__ == "__main__":
    k, a = sys.argv[1], sys.argv[2:]
    waves(a[0], a[1], a[2:]) if k == "waves" else infinity(a) if k == "infinity" else apart(*a)
