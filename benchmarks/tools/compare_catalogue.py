#!/usr/bin/env python3
"""Compare a binary's (2,2) strain with a catalogue waveform (roadmap 2g).

    python3 -I benchmarks/tools/compare_catalogue.py OURS.csv CATALOGUE.txt --mass M [--before 150] [--after 80]

OURS.csv: the CSV of `nr-run waves ... --out` (u, rh_l2m2_re, rh_l2m2_im at infinity, in code units).
CATALOGUE.txt: three columns t, Re h22, Im h22 in units of the catalogue's total mass, e.g. from the SXS
catalogue (the `sxs` Python package: `sim = sxs.load("SXS:BBH:1132")`, `h = sim.h`, the (2,2) column of
`h[:, h.index(2, 2)]`, written with numpy.savetxt).
--mass: our total mass in code units (for Bowen-York runs the sum of the initial horizon masses), so that our
time and strain are put in the catalogue's units (u/M, r h/M).

Both waveforms are aligned at the peak of |h22|; then the time shift and phase that maximise the overlap are
found over the window [peak - before, peak + after]. Printed: the peak amplitudes, the instantaneous frequency
at the peak and in the ringdown, and the mismatch 1 - max |<a, b>| / (|a| |b|) over the window (flat noise).
The two conventions for h (h = h+ - i hx or its conjugate) are both tried; the better one is reported.
"""
import argparse
import csv

import numpy as np


def ours(path, mass):
    with open(path) as f:
        rows = list(csv.reader(f))
    head, data = rows[0], np.array(rows[1:], dtype=float)
    u = data[:, head.index("u")] / mass
    h = (data[:, head.index("rh_l2m2_re")] + 1j * data[:, head.index("rh_l2m2_im")]) / mass
    return u, h


def catalogue(path):
    d = np.loadtxt(path)
    return d[:, 0], d[:, 1] + 1j * d[:, 2]


def freq(t, h):
    """Instantaneous frequency |d arg h / dt|."""
    ph = np.unwrap(np.angle(h))
    return np.abs(np.gradient(ph, t))


def mismatch(t, a, b_of_t, shifts):
    """1 - max over time shift and phase of |<a, b>| / (|a| |b|) on the samples t."""
    best = (1.0, 0.0, 0.0)
    na = np.sqrt(np.sum(np.abs(a) ** 2))
    for s in shifts:
        b = b_of_t(t + s)
        nb = np.sqrt(np.sum(np.abs(b) ** 2))
        ov = np.sum(a * np.conj(b))
        m = 1.0 - abs(ov) / (na * nb)
        if m < best[0]:
            best = (m, s, np.angle(ov))
    return best


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("ours")
    ap.add_argument("catalogue")
    ap.add_argument("--mass", type=float, required=True)
    ap.add_argument("--before", type=float, default=150.0)
    ap.add_argument("--after", type=float, default=80.0)
    a = ap.parse_args()
    u, h = ours(a.ours, a.mass)
    tc, hc = catalogue(a.catalogue)
    pu, pc = np.argmax(np.abs(h)), np.argmax(np.abs(hc))
    u, tc = u - u[pu], tc - tc[pc]
    win = (u >= -a.before) & (u <= a.after)
    if u[0] > -a.before:
        print(f"note: our waveform starts at {u[0]:.1f} M before the peak; the window is cut there")
    t = u[win]
    print(f"peak |h22|: ours {abs(h[pu]):.4f}, catalogue {abs(hc[pc]):.4f} (ratio {abs(h[pu]) / abs(hc[pc]):.4f})")
    fo, fc = freq(u, h), freq(tc, hc)
    print(f"frequency at the peak: ours {fo[pu]:.4f}, catalogue {fc[pc]:.4f} (1/M)")
    rd = lambda tt, ff: np.median(ff[(tt > 10) & (tt < 30)])
    print(f"ringdown frequency (10-30 M after the peak, median): ours {rd(u, fo):.4f}, catalogue {rd(tc, fc):.4f}")
    shifts = np.linspace(-5, 5, 201)
    res = []
    for conj in (False, True):
        hh = np.conj(h) if conj else h
        cat = lambda tt: np.interp(tt, tc, hc.real) + 1j * np.interp(tt, tc, hc.imag)
        m, s, phi = mismatch(t, hh[win], cat, shifts)
        res.append((m, s, phi, conj))
    m, s, phi, conj = min(res)
    print(f"mismatch over [{-a.before:g}, {a.after:g}] M about the peak: {m:.2e} (time shift {s:+.2f} M, phase {phi:+.3f},"
          f" {'conjugated' if conj else 'same'} convention)")


if __name__ == "__main__":
    main()
