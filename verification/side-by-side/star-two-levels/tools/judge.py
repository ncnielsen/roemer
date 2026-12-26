"""judge.py RUNS_FOLDER [OUT.npz]: the drift of the central density by ../PLAN.md, sections 3 and 4"""
import glob, os, sys
import h5py, numpy as np

SPACINGS, ROWS = (1.0, 0.75, 0.5, 0.375), ("mc", "wenoz", "own")


def centre(folder, h):
    t, r = [], []
    for f in sorted(glob.glob(os.path.join(folder, "star.out2.*.athdf"))):
        with h5py.File(f) as q:
            rho = q["hydro"][0, :, 0]; x, y = q["x1v"][()], q["x2v"][()]; m = q["Levels"][()] == 1
            v = [rho[b][np.ix_(abs(abs(y[b]) - h / 2) < 1e-6, abs(abs(x[b]) - h / 2) < 1e-6)] for b in np.where(m)[0]]
            v = np.concatenate([a.ravel() for a in v]); assert len(v) >= 4 and abs(q["x3v"][()][m] - h / 2).max() < 1e-6
            t.append(float(q.attrs["Time"])); r.append(v.mean())
    return np.array(t), np.array(r)


if __name__ == "__main__":
    D, keep = {}, {}
    for row in ROWS:
        for h in SPACINGS:
            p = os.path.join(sys.argv[1], f"{row}_{h:g}"); t, r = centre(p, h); assert t[-1] > 49.2, (p, t[-1])
            y = r / r[0] - 1; m = t >= 25; D[row, h] = y[m].mean(); keep[f"{row}_{h:g}"] = np.array([t, y])
            M = np.loadtxt(os.path.join(p, "star.hst"))
            print(f"{row:6} {h:5g}: drift {100 * D[row, h]:+8.3f} %, oscillation {100 * y[m].std():.3f} %, at t = {t[-1]:.2f} {100 * y[-1]:+.3f} %, rest mass {M[-1, 3] / M[0, 3] - 1:+.2e}")
    for row in ROWS:
        a, b = D[row, 0.75], D[row, 0.5]; pair = "0.75 to 0.5"
        if a * b < 0 or max(abs(a), abs(b)) < 1e-3: a, b, pair = b, D[row, 0.375], "0.5 to 0.375 (sign changed, or both below 1e-3)"
        h1, h2 = (0.75, 0.5) if pair == "0.75 to 0.5" else (0.5, 0.375)
        print(f"{row:6} {'FALLS' if abs(b) <= 2 / 3 * abs(a) else 'DOES NOT FALL'}: ratio {abs(b / a):.2f} from {pair}, order {np.log(abs(a / b)) / np.log(h1 / h2):.2f}")
    if len(sys.argv) > 2: np.savez(sys.argv[2], **keep)
