import os
"""Shared analysis for the BNS benchmark comparison (Roemer runs n64/n96/n128)."""
import h5py, numpy as np
from scipy.interpolate import CubicSpline

D = os.environ.get("BNS_DATA", "results") + "/"  # folder with the runs' outputs n64.h5, n96.h5, n128.h5; figures go to D/fig
RUNS = ["n64", "n96", "n128"]
NPTS = {"n64": 64, "n96": 96, "n128": 128}
DX = {"n64": 0.375, "n96": 0.25, "n128": 0.1875}
MADM = 2.998438          # CoRe BAM:0027 id_ADM_mass
MBIN = 3.029685          # CoRe BAM:0027 id_mass (sum of isolated grav. masses), Bernuzzi's M
TSUN = 4.925490947e-6    # s
RADII = [100.0, 200.0, 300.0, 400.0]
OMEGA_INIT = 0.055 / MBIN   # CoRe id_gw_frequency_Momega22 = 0.055 (M = binary mass) -> rad per Msun

def load(run):
    return h5py.File(D + run + ".h5", "r")

def psi4(f, r, l=2, m=2):
    w = f["waves"]
    return w["t"][:], w[f"r{int(r)}_l{l}m{m}_re"][:] + 1j * w[f"r{int(r)}_l{l}m{m}_im"][:]

def rstar(r, M=MADM):
    R = r * (1 + M / (2 * r)) ** 2
    return R, R + 2 * M * np.log(R / (2 * M) - 1)

def ffi(t, p4, w0, tmax=None):
    """h = ∬ψ4 by fixed-frequency integration (Reisswig & Pollney 2011): h~(ω) = -ψ4~(ω)/max(|ω|,ω0)²."""
    if tmax is not None:
        k = t <= tmax; t, p4 = t[k], p4[k]
    dt = t[1] - t[0]
    n = len(t)
    om = 2 * np.pi * np.fft.fftfreq(n, dt)
    den = np.maximum(np.abs(om), w0) ** 2
    h = np.fft.ifft(-np.fft.fft(p4) / den)
    return t, h

def phase(h):
    return -np.unwrap(np.angle(h))   # increasing for h ~ A e^{-i phi}

def peak(t, a, tmin, tmax):
    """Peak time/value of a sampled amplitude by a cubic spline (searched in [tmin, tmax])."""
    k = (t >= tmin) & (t <= tmax)
    i = np.argmax(np.where(k, a, -np.inf))
    cs = CubicSpline(t[i - 6:i + 7], a[i - 6:i + 7])
    tt = np.linspace(t[i - 1], t[i + 1], 2001)
    j = np.argmax(cs(tt))
    return tt[j], cs(tt[j])

def strain_r(run, r, w0=None, tmax=None, l=2, m=2):
    f = load(run)
    t, p = psi4(f, r, l, m)
    t, h = ffi(t, p, w0 if w0 is not None else 0.75 * OMEGA_INIT, tmax)
    return t, h

def extrapolate(run, w0=None, tmax=None, order=1, radii=RADII):
    """R h at null infinity: amplitude and phase each fitted by a polynomial in 1/R across radii at fixed u."""
    us, amps, phs, Rs = [], [], [], []
    for r in radii:
        t, h = strain_r(run, r, w0, tmax)
        R, rs = rstar(r)
        us.append(t - rs); amps.append(R * np.abs(h)); phs.append(phase(h)); Rs.append(R)
    u0 = max(u[0] for u in us); u1 = min(u[-1] for u in us)
    dt = us[0][1] - us[0][0]
    u = np.arange(u0, u1, dt)
    A = np.array([CubicSpline(us[i], amps[i])(u) for i in range(len(radii))])
    P = np.array([CubicSpline(us[i], phs[i])(u) for i in range(len(radii))])
    # make phases consistent (same branch) relative to the outermost radius near u0
    for i in range(len(radii)):
        k = (u > 300) & (u < 1500)
        P[i] -= 2 * np.pi * np.round(np.median(P[i][k] - P[-1][k]) / (2 * np.pi))
    x = 1.0 / np.array(Rs)
    V = np.vander(x, order + 1, increasing=True)
    cA = np.linalg.lstsq(V, A, rcond=None)[0]
    cP = np.linalg.lstsq(V, P, rcond=None)[0]
    return u, cA[0], cP[0]
