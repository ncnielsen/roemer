#!/usr/bin/env python3
"""Compare a binary's (2,2) mode with a catalogue waveform (roadmap 2g).

    python3 -I benchmarks/tools/compare_catalogue.py OURS.csv CATALOGUE.txt --mass M [--before 150] [--after 30]

OURS.csv: the CSV of `roemer waves ... --out` (u, rpsi4_l2m2_re/_im and rh_l2m2_re/_im at infinity, code units).
CATALOGUE.txt: three columns t, Re h22, Im h22 in units of the catalogue's total mass, e.g. from the SXS
catalogue (the `sxs` Python package: `sim = sxs.load("SXS:BBH:1132")`, `h = sim.h`, the (2,2) column of
`h[:, h.index(2, 2)]`, written with numpy.savetxt).
--mass: our total mass in code units (for Bowen-York runs the sum of the initial horizon masses), so that our
time, strain and Psi4 are put in the catalogue's units (u/M, r h/M, r Psi4 M).

Both quantities are compared: the strain h and Psi4 (the catalogue's Psi4 = d^2h/dt^2, by differences on a
0.05 M grid). Our strain is the fixed-frequency integral of our Psi4 (roemer waves); for a short record it
depends on the integration's cut-off, our Psi4 does not. For each: the peak amplitude and time (a parabola
fitted over +-4 M about the maximum), the frequency at the peak, and the mismatch
1 - max |<a, b>| / (|a| |b|) (flat noise) over [peak - before, peak + after], maximised over a time shift
(+-5 M) and a phase, both conventions for h (h = h+ - i hx or its conjugate) tried. For Psi4 also the ringdown
frequency and damping rate, by straight-line fits of the phase and of log |Psi4| from 10 M after its peak to
the end of our record (at most 30 M), the same window for both.
"""
import argparse
import csv

import numpy as np


def ours(path, mass):
    """u/M, r h/M and r Psi4 M of the (2,2) mode."""
    with open(path) as f:
        rows = list(csv.reader(f))
    head, data = rows[0], np.array(rows[1:], dtype=float)
    col = lambda name: data[:, head.index(name + "_re")] + 1j * data[:, head.index(name + "_im")]
    return data[:, head.index("u")] / mass, col("rh_l2m2") / mass, col("rpsi4_l2m2") * mass


def catalogue(path, span=2000.0, dt=0.05):
    """t, h and Psi4 = d^2h/dt^2 of the last `span` M of the catalogue waveform, on an even grid."""
    d = np.loadtxt(path)
    t = np.arange(d[-1, 0] - span, d[-1, 0], dt)
    h = np.interp(t, d[:, 0], d[:, 1]) + 1j * np.interp(t, d[:, 0], d[:, 2])
    return t, h, np.gradient(np.gradient(h, t), t)


def peak(t, x, half=4.0):
    """Time and value of the maximum of |x|: a parabola fitted (least squares) to |x| within +-half M of the largest
    sample, which smooths the sample-to-sample noise of our extrapolated Psi4."""
    a = np.abs(x)
    k = np.argmax(a)
    s = np.abs(t - t[k]) <= half
    c = np.polyfit(t[s] - t[k], a[s], 2)
    dt = -c[1] / (2 * c[0])
    return t[k] + dt, np.polyval(c, dt)


def freq(t, x):
    """Instantaneous frequency |d arg x / dt|."""
    return np.abs(np.gradient(np.unwrap(np.angle(x)), t))


def ringdown(t, x, lo, hi):
    """Frequency and damping rate from straight-line fits over [lo, hi] (t measured from the peak)."""
    s = (t >= lo) & (t <= hi)
    return abs(np.polyfit(t[s], np.unwrap(np.angle(x[s])), 1)[0]), -np.polyfit(t[s], np.log(np.abs(x[s])), 1)[0]


def mismatch(t, a, tc, b, shifts=np.linspace(-5, 5, 201)):
    """1 - max over time shift, phase and convention of |<a, b>| / (|a| |b|) on the samples t.
    Returns (m, shift, conj, phase): a (conjugated if conj) is closest to b(t + shift) exp(i phase)."""
    best = (1.0, 0.0, False, 0.0)
    na = np.sqrt(np.sum(np.abs(a) ** 2))
    for s in shifts:
        bb = np.interp(t + s, tc, b.real) + 1j * np.interp(t + s, tc, b.imag)
        nb = np.sqrt(np.sum(np.abs(bb) ** 2))
        for conj in (False, True):
            ov = np.sum((np.conj(a) if conj else a) * np.conj(bb))
            m = 1.0 - abs(ov) / (na * nb)
            if m < best[0]:
                best = (m, s, conj, np.angle(ov))
    return best


def compare(u, x, tc, xc, before, after):
    """Peak, frequency at the peak and mismatch of ours (u, x) against the catalogue (tc, xc)."""
    (pu, au), (pc, ac) = peak(u, x), peak(tc, xc)
    fo, fc = np.interp(pu, u, freq(u, x)), np.interp(pc, tc, freq(tc, xc))
    w = (u - pu >= -before) & (u - pu <= after)
    m, s, conj, phi = mismatch(u[w] - pu, x[w], tc - pc, xc)
    return dict(t_peak=pu, t_peak_cat=pc, amp=au, amp_cat=ac, f_peak=fo, f_peak_cat=fc, mismatch=m, shift=s,
                conj=conj, phase=phi,
                window=(max(-before, u[0] - pu), min(after, u[-1] - pu)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("ours")
    ap.add_argument("catalogue")
    ap.add_argument("--mass", type=float, required=True)
    ap.add_argument("--before", type=float, default=150.0)
    ap.add_argument("--after", type=float, default=30.0)
    a = ap.parse_args()
    u, h, p = ours(a.ours, a.mass)
    tc, hc, pc = catalogue(a.catalogue)
    for name, x, xc in (("h", h, hc), ("Psi4", p, pc)):
        r = compare(u, x, tc, xc, a.before, a.after)
        print(f"{name}: peak |{name}| ours {r['amp']:.4f}, catalogue {r['amp_cat']:.4f}"
              f" (ratio {r['amp'] / r['amp_cat']:.4f}), at u = {r['t_peak']:.2f} M;"
              f" frequency at the peak ours {r['f_peak']:.4f}, catalogue {r['f_peak_cat']:.4f};"
              f" mismatch over [{r['window'][0]:.1f}, {r['window'][1]:.1f}] M: {r['mismatch']:.2e}"
              f" (shift {r['shift']:+.2f} M, {'conjugated' if r['conj'] else 'same'} convention)")
    tp, tpc = peak(u, p)[0], peak(tc, pc)[0]
    print(f"h peak before the Psi4 peak by: ours {tp - peak(u, h)[0]:.2f} M, catalogue {tpc - peak(tc, hc)[0]:.2f} M")
    hi = min(30.0, u[-1] - tp)
    (w, g), (wc, gc) = ringdown(u - tp, p, 10.0, hi), ringdown(tc - tpc, pc, 10.0, hi)
    print(f"Psi4 ringdown ([10, {hi:.1f}] M after its peak): frequency ours {w:.4f}, catalogue {wc:.4f};"
          f" damping rate ours {g:.4f}, catalogue {gc:.4f} (1/M)")


if __name__ == "__main__":
    main()
