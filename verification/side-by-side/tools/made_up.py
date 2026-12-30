"""Made-up slices in the form of GR-Athena++'s files, for the tests of the judges: write(FOLDER, H, T, RHO)."""
import glob, os
import h5py, numpy as np


def write(folder, h, times, rho, tag="out2", levels=1, n=8):
    """Four blocks of n x n cells round the centre on the finest level (with 2 cells of overlap, as ghost cells), one coarse block beside."""
    os.makedirs(folder, exist_ok=True)
    for f in glob.glob(os.path.join(folder, f"star.{tag}.*.athdf")): os.remove(f)
    c = lambda s: (np.arange(-2, n + 2) + 0.5) * h if s > 0 else (np.arange(-n - 2, 2) + 0.5) * h
    x = np.array([c(1), c(-1), c(1), c(-1), 50 * h + c(1)]); y = np.array([c(1), c(1), c(-1), c(-1), 50 * h + c(1)])
    for k, (t, r) in enumerate(zip(times, rho)):
        with h5py.File(os.path.join(folder, f"star.{tag}.{k:05d}.athdf"), "w") as f:
            f.attrs["Time"] = t
            q = np.array([r * np.exp(-(x[b][None, :] ** 2 + y[b][:, None] ** 2 - h * h / 2) / 50) for b in range(5)])
            f["hydro"] = q[None, :, None]; f["x1v"], f["x2v"], f["x3v"] = x, y, np.full((5, 1), h / 2)
            f["Levels"] = np.array([levels - 1] * 4 + [0])
