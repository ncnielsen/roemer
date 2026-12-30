"""The scalar's average over the horizon from a run of GRFolres: read_run.py RUN_FOLDER OUT.csv
Per output: t, the average of (phi - 1)/lambda over the horizon's area (in units of 1/M^2, to compare with 11/6 and 1.7665), the area, the least chi on the horizon, the largest |phi - 1 - average| there.
From data/stats_AH1.dat (time and number of each file) and data/coords/coords_AH1_NNNNNN.dat (theta, phi, r, then the fields at the horizon's points)."""
import glob, os, sys
import numpy as np
from make_runs import FAR, LAMBDA

FIELDS = ["chi", "phi", "h11", "h12", "h13", "h22", "h23", "h33"]


def rows(path):
    with open(path) as f: return np.array([[float(q) for q in l.split()] for l in f if l.strip() and l.lstrip()[0] != "#"], ndmin=2)


def average(a):
    """a: rows theta, phi, r, chi, phi, h11..h33 on a grid of theta and phi. Area by second-order differences of the surface."""
    th, ph = np.unique(np.round(a[:, 0], 9)), np.unique(np.round(a[:, 1], 9)); nt, np_ = len(th), len(ph); assert len(a) == nt * np_, "not a full grid of angles"
    a = a[np.lexsort((a[:, 1], a[:, 0]))].reshape(nt, np_, -1); r = a[..., 2]; T, F = np.meshgrid(th, ph, indexing="ij"); chi, phi = a[..., 3], a[..., 4]
    n = np.stack([np.sin(T) * np.cos(F), np.sin(T) * np.sin(F), np.cos(T)]); nt_ = np.stack([np.cos(T) * np.cos(F), np.cos(T) * np.sin(F), -np.sin(T)]); nf = np.stack([-np.sin(T) * np.sin(F), np.sin(T) * np.cos(F), 0 * T])
    df = 2 * np.pi / np_; assert np.allclose(np.diff(ph), df, atol=1e-6); rt = np.gradient(r, th, axis=0, edge_order=2); rf = (np.roll(r, -1, 1) - np.roll(r, 1, 1)) / (2 * df)
    h = a[..., 5:]; g = np.array([[h[..., 0], h[..., 1], h[..., 2]], [h[..., 1], h[..., 3], h[..., 4]], [h[..., 2], h[..., 4], h[..., 5]]]) / chi
    A, B = rt * n + r * nt_, rf * n + r * nf; q = lambda u, v: np.einsum("ij...,i...,j...->...", g, u, v); dA = np.sqrt(np.maximum(q(A, A) * q(B, B) - q(A, B) ** 2, 0))
    full = th[-1] > 0.6 * np.pi; end = np.pi if full else np.pi / 2; edge = np.concatenate([[0.0], 0.5 * (th[1:] + th[:-1]), [end]]); w = np.diff(edge)[:, None] * df * dA * (1 if full else 2)
    area = w.sum(); u = (phi - FAR) / LAMBDA; mean = (w * u).sum() / area; return mean, area, chi.min(), np.abs(u - mean).max()


def main(folder, out):
    stats = sorted(glob.glob(folder + "/data/stats_AH*.dat"))[0]; got = []
    for q in rows(stats):
        p = glob.glob(folder + f"/data/coords/coords_AH*_{int(round(q[1])):06d}.dat")
        if p and np.isfinite(q[2]): got.append((q[0], *average(rows(p[0]))))
    with open(out, "w") as f: f.write("t,phi,area,least_chi,spread\n"); f.writelines(",".join(f"{v:.10g}" for v in r) + "\n" for r in got)


if __name__ == "__main__": main(*sys.argv[1:3])
