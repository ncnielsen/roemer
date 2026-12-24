"""Which way to infinity should be the default? Waves with a known answer (../../plan_waves_default.md, whose marks this applies).

    default_choice.py > ../../results/waves_formula/default_choice.txt        (numpy, h5py; a minute or two)"""
import contextlib, io
import numpy as np
with contextlib.redirect_stdout(io.StringIO()):
    from synthetic import A, EJ, M, N, f_series, modes, nak, spec, star
W0 = .066; w = 2 * np.pi * np.fft.fftfreq(N, 1.)
SPHERES = [(30, 40, 50), (30, 45, 60), (50, 75, 100), (100, 150, 200), (30, 40, 50, 60, 70), (60, 80, 100, 130)]
WAYS = ["order 2 (today)", "order 1", "rule", "formula"]
FLOOR = {"mismatch": 1e-4, "E": .5, "J": .5}       # below it (E, J in %) two ways count as equally good

def edge(x): return 0. if x <= 0 else 1. if x >= 1 else (lambda a, b: a / (a + b))(np.exp(-1 / x), np.exp(-1 / (1 - x)))

def invented(kind):
    """The two invented signals of the test formula_against_a_known_answer (waveforms.rs), on this grid of frequencies."""
    out = {k: np.zeros(N, complex) for k in modes}; dw = 2 * np.pi / N
    for l in (2, 3, 4):
        for i in range(N):
            x = -w[i]                                 # the component exp(-i x u)
            if not .05 < x < .9: continue
            start, peak = (.05 * l if kind == "inspiral" else .1), .27 * l
            band = edge((x - start) / (.6 * start)) * edge((.9 - x) / .15)
            size = ((x / peak) ** (5 / 6) if kind == "inspiral" else 1.) * band * (np.exp(-((x - peak) / .07) ** 2) if x > peak else 1.) * .05 * [1, .25, .12][l - 2]
            a = size * np.exp(1j * (150 * x - 90 * (x - .1) * np.exp(-(x - .1) / .12))) + band * .01 * np.exp(-((x - .5) / .12) ** 2) * np.exp(-15j * x)
            out[l, l][i] = a * dw * N; out[l, -l][-i % N] = np.conj(a) * dw * N
    return out

C = {}
def transfer(l, r):
    if (l, r) not in C: C[l, r] = np.array([0 if abs(x) < .049 or abs(x) > 1.2 else f_series(l, -x, A(r)) / (1 - 2 * M / A(r)) * np.exp(-1j * x * star(r)) for x in w])
    return C[l, r]

def fine(F, k):
    G = np.zeros(N * k, complex); G[:N // 2] = F[:N // 2]; G[-N // 2:] = F[-N // 2:]; return np.fft.ifft(G) * k

def shifted(x, q):
    """The program's cubic interpolation, at places q in samples, periodic."""
    i = np.floor(q).astype(int); s = q - i; g = lambda j: x[(i + j) % len(x)]
    return g(-1) * (-s * (s - 1) * (s - 2) / 6) + g(0) * ((s + 1) * (s - 1) * (s - 2) / 2) + g(1) * (-(s + 1) * s * (s - 2) / 2) + g(2) * ((s + 1) * s * (s - 1) / 6)

def per_period(x):
    p = int(np.argmax(abs(x))); return 4 * np.pi / abs(np.angle(x[(p + 1) % len(x)] * np.conj(x[p - 1])))

def mismatch(a, F, k):
    """1 - overlap with the truth of spectrum F over 150 before to 26 after its peak, over shifts of +-5 and a phase."""
    b = fine(F, k); p = int(np.argmax(abs(b))); j = np.arange(p - 150 * k, p + 26 * k + 1) % len(b); a = a[j]; best = 1.
    for s in np.linspace(-5, 5, 401):
        c = fine(F * np.exp(1j * w * s), k)[j]; best = min(best, 1 - abs(np.vdot(a, c)) / np.linalg.norm(a) / np.linalg.norm(c))
    return best

def case(S, rr, k, grid):
    dt = 1 / k; u = np.arange(N * k)
    # the damping by a coarse outer grid: 0.5 % of the energy at the outermost sphere, 0.2 % at the next (as in synthetic.py)
    damp = {rr[-1]: .0025, rr[-2]: .001} if grid else {}
    D = {(r, l, m): fine(S[l, m] * transfer(l, r) * np.exp(-damp.get(r, 0) * (w / .5) ** 6), k) for r in rr for l, m in modes}
    X = {}
    for o in (1, 2):
        V = np.vander([1 / A(r) for r in rr], o + 1, increasing=True)
        X[o] = {(l, m): np.linalg.lstsq(V, np.array([shifted(D[r, l, m], u + star(r) * k) for r in rr]), rcond=None)[0][0] for l, m in modes}
    # the program's formula: without the term -3M/(2R^2) that nak() keeps at order 2
    r = rr[-1]; Q = A(r); F = {}
    for l, m in modes:
        x = np.fft.fft(D[r, l, m]); W = 2 * np.pi * np.fft.fftfreq(len(x), dt); I = 1j * np.where(abs(W) < W0, np.where(W < 0, -W0, W0), W); lam = (l - 1) * (l + 2)
        F[l, m] = np.fft.ifft((1 - 2 * M / Q) * x * (1 - lam / (2 * Q) / I + lam * (l * l + l - 4) / (8 * Q * Q) / I ** 2) * np.exp(1j * W * star(r)))
    n = per_period(D[r, 2, 2]); X["rule"] = X[2] if max(rr) >= 2 * min(rr) and n >= 20 else X[1]
    T = {q: fine(S[q], k) for q in modes}; E, J = EJ(T, dt, W0); out = {}
    for name, Y in zip(WAYS, (X[2], X[1], X["rule"], F)):
        e, j = EJ(Y, dt, W0); out[name] = {"mismatch": mismatch(Y[2, 2], S[2, 2], k), "E": 100 * (e / E - 1), "J": 100 * (j / J - 1)}
    return n, out

if __name__ == "__main__":
    rows = []
    for kind, S in (("R1", spec), ("inspiral", invented("inspiral")), ("flat", invented("flat"))):
        for rr in SPHERES:
            for k in (1, 2, 4):
                for grid in (False, True):
                    n, o = case(S, rr, k, grid); rows.append(o)
                    print(f"{kind:8s} {str(rr):21s} every {1 / k:<4g} {n:3.0f} a period {'damped' if grid else 'clean ':6s} " + " | ".join(f"{q}: {v['mismatch']:.1e} {v['E']:+.1f}/{v['J']:+.1f}" for q, v in o.items()), flush=True)
    print(f"\n{len(rows)} cases, three measures each: mismatch of (2,2), error of E, error of J (%)")
    f = lambda o, q, m: max(abs(o[q][m]), FLOOR[m])
    for q in WAYS[1:]:
        r = [(f(o, q, m) / f(o, WAYS[0], m), m, i) for i, o in enumerate(rows) for m in FLOOR]; worse, better = sum(x[0] > 1.5 for x in r), sum(x[0] < 1 / 1.5 for x in r)
        print(f"{q:16s} against today: better by 1.5 in {better}, worse by 1.5 in {worse} of {len(r)}, worst x {max(r)[0]:.2g} ({max(r)[1]}, case {max(r)[2] + 1}): {'MAY become the default' if worse == 0 and better else 'may NOT'}")
    for q in WAYS:
        print(f"{q:16s} largest: " + ", ".join(f"{m} {max(abs(o[q][m]) for o in rows):.2g}" for m in FLOOR) + "; middle: " + ", ".join(f"{m} {np.median([abs(o[q][m]) for o in rows]):.2g}" for m in FLOOR))
