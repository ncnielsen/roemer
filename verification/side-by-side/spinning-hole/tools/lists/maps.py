"""The peaks by shell, by the rules of ../../PEAKS.md, section 1: maps.py FOLDER (with ours/ and spectre/)"""
import csv, os, sys
import numpy as np
SH = ["S0", "S1", "S2", "S3", "S4"]


def ours(folder):
    S = {}
    for q in csv.DictReader(open(os.path.join(folder, "shells.csv"))):
        S.setdefault(q["group"], []).append((float(q["t"]), float(q["metric_error2"]) ** .5, float(q["constraint2"]) ** .5))
    return {SH[i]: np.array(S[k]).T for i, k in enumerate(list(S)[:5])}


def spectre(f):
    import h5py
    S = {}
    with h5py.File(f) as h:
        for i in range(5):
            d = h[f"Shell{i}.dat"]; L = [str(x) for x in d.attrs["Legend"]]; d = d[()]; d = d[np.argsort(d[:, 0])]
            col = lambda n: d[:, next(j for j, x in enumerate(L) if n in x)]
            S[SH[i]] = np.array([d[:, 0], col("Error(SpacetimeMetric)"), col("GaugeConstraint")])
    return S


def curve(t, v):
    k = (t >= 100) & np.isfinite(v) & (v > 0); t, y = t[k], np.log(v[k])
    g = np.arange(t[0], t[-1] + 1e-9, 1.); y = np.interp(g, t, y)
    y = y - np.polyval(np.polyfit(g, y, 2), g)
    n = np.convolve(np.ones_like(y), np.ones(11), "same")
    return g, np.convolve(y, np.ones(11), "same") / n


def peaks(g, y, prom=.05):
    """(start, rise, top, prominence) of each peak; nothing that touches the ends"""
    out = []
    for i in range(1, len(y) - 1):
        if not (y[i] > y[i - 1] and y[i] >= y[i + 1]): continue
        hi = np.flatnonzero(y[:i] > y[i]); a = hi[-1] if len(hi) else 0
        hi = np.flatnonzero(y[i + 1:] > y[i]); b = i + 1 + hi[0] if len(hi) else len(y) - 1
        l, r = a + np.argmin(y[a:i + 1]), i + np.argmin(y[i:b + 1]); p = y[i] - max(y[l], y[r])
        if p >= prom: out.append((i, p))
    res, before = [], 0
    for i, p in out:  # the start: the lowest point between the peak before and this one
        l = before + np.argmin(y[before:i + 1]); up = l + np.flatnonzero(y[l:i + 1] < .5 * (y[l] + y[i]))[-1] + 1
        res.append((g[l], g[up], g[i], p)); before = i
    return res


def repeated(P):
    d = np.diff([p[2] for p in P])
    return len(P) >= 3 and np.all(np.abs(d / d.mean() - 1) <= .25), d


def word(L):
    if any(L[s] is None for s in ("S1", "S2", "S3")): return "not decided (too few matched)"
    a = [0, L["S3"], L["S2"], L["S1"]]; d = np.diff(a)
    if all(abs(x) <= 6 for x in a): return "starts everywhere at once"
    if 10 <= a[3] <= 42 and all(d >= -4): return "travels inwards"
    if -67 <= a[3] <= -17 and all(d <= 4): return "travels outwards"
    return "not decided"


def report(name, S):
    print(f"\n== {name}, to {S['S4'][0][-1]:g}M")
    for c, what in ((1, "metric error"), (2, "constraint")):
        R = {}
        for s in SH:
            g, y = curve(S[s][0], S[s][c]); P = peaks(g, y); R[s] = P; ok, d = repeated(P)
            print(f"{what:12} {s}: tops {[int(p[2]) for p in P]} rises {[int(p[1]) for p in P]} heights {[float(round(p[3], 2)) for p in P]} repeated {'yes, every %.0fM' % d.mean() if ok else 'no'}")
        L = {}
        for s in SH[:4]:
            m = [min((p[1] - q[1] for p in R[s]), key=abs) for q in R["S4"]] if R[s] else []
            L[s] = float(np.median(m)) if len(m) >= 3 and len(R[s]) >= 3 else None
        print(f"{what:12} lag behind S4: {L}: {word(L)}")
        T = {}
        for s in SH:
            t, v = S[s][0], S[s][c]; b = v[(t >= 100) & (t <= 200)].mean(); k = np.flatnonzero(~(v > 2 * b) & (t >= 100)); T[s] = float(t[k[-1]]) if k[-1] + 1 < len(t) else None
        print(f"{what:12} last passes twice its early mean at {T}")


if __name__ == "__main__":
    root = sys.argv[1]
    for n in ("low", "medium"): report("ours " + n, ours(os.path.join(root, "ours", n)))
    for n in ("A_coarse", "A_fine", "B_coarse", "B_fine", "B_fine_long", "B_third", "B_third_long", "C_coarse", "C_fine"):
        f = os.path.join(root, "spectre", n, "Reductions.h5")
        try: report("SpECTRE " + n, spectre(f))
        except Exception as e: print(f"\n== {n}: not read: {e!r}")
