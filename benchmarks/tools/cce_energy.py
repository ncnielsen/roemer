"""Energy and angular momentum radiated to null infinity from the output of `roemer cce`, by the method fixed in
verification/orbiting-binary/plan_waves_infinity_m48.md (before the run it judges).

usage: python3 cce_energy.py CCE.h5 [CCE.h5 ...]      (h5py, numpy)
E = 1/(16 pi) sum int |N_lm|^2 du,  J_z = 1/(16 pi) sum m int Im(h conj N) du, l = 2 to 4, over the whole record; h from the news
by fixed-frequency integration (cut-off 0.066 |m|/2). Also: the same from 110 before the peak of the news on (without the
initial burst), with the output thinned twofold, and the energy of l = 5 to 8 by itself."""
import sys
import h5py
import numpy as np

W0 = 0.066


def ffi(t, n, w0):
    om = 2 * np.pi * np.fft.fftfreq(len(t), t[1] - t[0])
    return np.fft.ifft(np.fft.fft(n) / (1j * np.where(np.abs(om) < w0, np.sign(om + 1e-30) * w0, om)))


def trapezoid(y, x):
    return float(np.sum((y[1:] + y[:-1]) * np.diff(x)) / 2)


def load(path):
    with h5py.File(path, "r") as f:
        g = f["news"]
        u = g[[k for k in g if "_" not in k][0]][:]
        raw = {tuple(map(int, k[1:-3].split("m"))): g[k][:] + 1j * g[k[:-3] + "_im"][:] for k in g if k.endswith("_re")}
    t = np.arange(u[0], u[-1], 0.2)
    return t, {k: np.interp(t, u, v.real) + 1j * np.interp(t, u, v.imag) for k, v in raw.items()}


def fluxes(t, N, start, lmin=2, lmax=4):
    s = t >= start
    E = J = 0.0
    for (l, m), n in N.items():
        if lmin <= l <= lmax:
            E += trapezoid(np.abs(n[s]) ** 2, t[s]) / (16 * np.pi)
            if m:
                h = ffi(t, n, W0 * abs(m) / 2)
                J += m * trapezoid((h[s] * np.conj(n[s])).imag, t[s]) / (16 * np.pi)
    return E, J


for path in sys.argv[1:]:
    t, N = load(path)
    peak = t[np.argmax(np.abs(N[2, 2]))]
    E, J = fluxes(t, N, t[0])
    Ec, Jc = fluxes(t, N, peak - 110)
    Et, Jt = fluxes(t[::2], {k: v[::2] for k, v in N.items()}, t[0])
    print(f"{path}: peak of the news at u = {peak:.1f}\n  JUDGED, whole record, l = 2-4:       E {E:.5f}  J {J:.4f}\n"
          f"  from 110 before the peak (no burst):  E {Ec:.5f}  J {Jc:.4f}\n  output thinned twofold:               E {Et:.5f}  J {Jt:.4f}\n"
          f"  l = 5-8 alone, whole record:          E {fluxes(t, N, t[0], 5, 8)[0]:.5f}; after the ringdown (peak + 60 on): {fluxes(t, N, peak + 60, 5, 8)[0]:.5f}")
