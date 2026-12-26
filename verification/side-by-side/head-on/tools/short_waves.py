"""Where our short waves are: short_waves.py FIELDS_FOLDER [T0 T1] (plane xz with psi4_re, H, M, Theta; ../PLAN.md, section 9).

The part with periods below 5.5 of every field at every point of a level, its rms on square rings round the middle (distance = the
larger of |x|, |z|, as the boxes are), and on the diagonals and axes apart; also the peak along time-distance (does it move out or stand?).
"""
import glob, os, sys
import h5py, numpy as np

NAMES = ("psi4_re", "H", "M", "Theta")


def load(folder, t0, t1):
    T, D = [], {}
    for p in sorted(glob.glob(os.path.join(folder, "*.h5"))):
        try:
            with h5py.File(p) as f:
                t = float(f.attrs["time"])
                if not t0 <= t <= t1:
                    continue
                T.append(t)
                for k, g in f.items():
                    l = int(k[5 : k.index("_")])
                    D.setdefault(l, dict(o=g.attrs["origin_xyz"], h=float(g.attrs["spacing"]), a=[]))["a"].append(np.stack([g[n][:, 0, :] for n in NAMES]))
        except OSError:
            break
    n = min(len(T), *(len(d["a"]) for d in D.values()))
    return np.array(T[:n]), {l: (d["o"], d["h"], np.array(d["a"][:n])) for l, d in D.items()}


def short(x, dt, cut=5.5):
    n = len(x)
    w = np.hanning(n).reshape(-1, *[1] * (x.ndim - 1))
    F = np.fft.rfft((x - x.mean(0)) * w, axis=0)
    F[np.fft.rfftfreq(n, dt) < 1 / cut] = 0
    return np.sqrt((np.abs(F) ** 2).sum(0) * 2 / n / (w**2).sum())


if __name__ == "__main__":
    t0, t1 = (float(a) for a in sys.argv[2:4]) if len(sys.argv) > 3 else (45, 180)
    T, D = load(sys.argv[1], t0, t1)
    print(f"{len(T)} outputs, t = {T[0]} to {T[-1]}; rms of the part with periods below 5.5, by distance from the middle")
    for l, (o, h, a) in sorted(D.items()):
        s = short(np.nan_to_num(a, nan=0.0), T[1] - T[0])
        s[np.isnan(a).any(0)] = np.nan
        z, x = (o[c] + h * np.arange(a.shape[-1]) for c in (2, 0))
        d = np.maximum(np.abs(z)[:, None], np.abs(x)[None])
        r = np.hypot(z[:, None], x[None])
        print(f"level {l}, spacing {h}: distance, r-weighted Psi4, then Psi4, H, M, Theta")
        for q in np.arange(h * round(d.max() / 2 / h), d.max() + h / 2, 2 * h) if l > 1 else np.arange(44, 97, 4):
            m = np.abs(d - q) <= h
            v = [np.sqrt(np.nanmean(s[i][m] ** 2)) if np.isfinite(s[i][m]).any() else np.nan for i in range(4)]
            print(f"  {q:6.1f}  {np.sqrt(np.nanmean((s[0] * r)[m] ** 2)) if np.isfinite(s[0][m]).any() else np.nan:.2e}  " + " ".join(f"{y:.2e}" for y in v))
