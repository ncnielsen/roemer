"""The energy radiated by a head-on collision, measured as ../plan_marks.md (check 1) prescribes: Psi4 modes l = 2, 4 (m = 0) at the observer's radii, times the
areal radius, against u = t - r*; at every u a straight line in 1/R through the radii gives the value at infinity; the record from u = 20 M, both ends tapered
over 10 M; one time integral by fixed-frequency integration (omega0 = 0.1/M); E = sum over l of the integral of |int psi dt|^2 dt / 16 pi. M = 1."""
import re, h5py, numpy as np

def integral(x, dt, w0):
    """fixed-frequency integration of a real series"""
    n = 4 * len(x); w = 2 * np.pi * np.fft.fftfreq(n, dt); f = np.fft.fft(x, n)
    return np.fft.ifft(f / (1j * np.where(np.abs(w) < w0, np.where(w < 0, -w0, w0), w)))[: len(x)].real

def energy(path, w0=0.1, u0=20.0, taper=10.0, M=1.0, r_max=40.0):
    f = h5py.File(path, "r"); s = f["waves"]; t = s["t"][:]
    radii = sorted({float(re.match(r"r([\d.]+)_l", k).group(1)) for k in s if re.match(r"r([\d.]+)_l", k)})
    radii = [r for r in radii if r <= r_max]  # amendment of 23 December, 17:25: r = 45 lies too near a face of its box
    name = lambda r, l: next(k for k in s if re.match(rf"r{r:g}(\.0)?_l{l}m0_re$", k))
    R = np.array([r * (1 + M / (2 * r)) ** 2 for r in radii]); rs = R + 2 * M * np.log(R / (2 * M) - 1)
    dt = t[1] - t[0]; u = np.arange(u0, t[-1] - rs[-1], dt)
    ramp = lambda x: 0.5 * (1 - np.cos(np.pi * np.clip(x / taper, 0, 1))); win = ramp(u - u[0]) * ramp(u[-1] - u)
    def E(psi, w): return float(np.sum(integral(psi * win, dt, w) ** 2) * dt / (16 * np.pi))
    out = {"radii": radii, "u_end": float(u[-1])}; parts, order2, low, at = [], [], [], np.zeros(len(radii))
    for l in (2, 4):
        p = np.array([np.interp(u, t - x, a * s[name(r, l)][:]) for r, a, x in zip(radii, R, rs)])
        fit = lambda k: np.linalg.lstsq(np.vander(1 / R, k + 1, increasing=True), p, rcond=None)[0][0]
        parts.append(E(fit(1), w0)); order2.append(E(fit(2), w0)); low.append(E(fit(1), w0 / 2)); at += [E(q, w0) for q in p]
    out.update(E_inf=sum(parts), share_l2=parts[0] / sum(parts), E_order2=sum(order2), E_half_omega0=sum(low), E_at_radii=[float(x) for x in at])
    h = next((f[k] for k in f if k.startswith("horizon") and "M_irr" in f[k]), None)
    if h is not None:
        k = np.isfinite(h["M_irr"][:]); out["horizon_from"] = float(h["t"][:][k][0]) if k.any() else None; out["M_irr_last"] = float(h["M_irr"][:][k][-1]) if k.any() else None
    return out
if __name__ == "__main__":
    import sys; print(energy(sys.argv[1])); print("all spheres, reported only:", energy(sys.argv[1], r_max=1e9))
