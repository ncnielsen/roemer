"""Our recorded spheres as a simulation folder that the other tool reads: record.py RUN.h5|made-up FOLDER     (needs h5py)

Writes FOLDER/mp_Psi4.h5, tables (t, re, im) named l<l>_m<m>_r<R>. R is the areal radius; Psi4 is divided by (1 + M/2r)^4 as ours is for this old record
(its angular vectors have unit length in the flat metric). "made-up": a wave whose strain at infinity is known, made_up() below."""
import os
import sys

import h5py
import numpy as np

import common


def made_up(u):
    """(strain, its second derivative) at infinity of the made-up wave, all modes: a burst that comes and goes."""
    out = {}
    for l, m in common.MODES:
        w, s, x = 0.35 * (np.sign(m) or 1), 14.0, u - 85.0
        h = 0.1 / l * np.exp(-x**2 / 2 / s**2 - 1j * w * x)
        a = -x / s**2 - 1j * w
        out[l, m] = h, h * (a * a - 1 / s**2)
    return out


def write(folder, psi4, t):
    os.makedirs(folder)
    with h5py.File(f"{folder}/mp_Psi4.h5", "w") as f:
        for (l, m, R), y in psi4.items():
            f[f"l{l}_m{m}_r{R:.10f}"] = np.c_[t, y.real, y.imag]


if __name__ == "__main__":
    source, folder = sys.argv[1:3]
    psi4 = {}
    if source == "made-up":
        t = np.arange(251.0)
        for r in common.RADII:
            R = common.areal(r)
            for (l, m), (_, dd) in made_up(t - common.tortoise(R)).items():
                psi4[l, m, R] = dd * (1 + 3 / R + 20j / R**2) / R                       # exactly a polynomial of order 2 in 1/R
    else:
        with h5py.File(source) as f:
            g = f["waves"]
            assert "psi4_vectors" not in f.attrs, "a new record: its Psi4 needs no division"
            t = g["t"][:]
            for r in common.RADII:
                for l, m in common.MODES:
                    psi4[l, m, common.areal(r)] = (g[f"r{r:.0f}_l{l}m{m}_re"][:] + 1j * g[f"r{r:.0f}_l{l}m{m}_im"][:]) / (1 + common.MASS / 2 / r) ** 4
    write(folder, psi4, t)
