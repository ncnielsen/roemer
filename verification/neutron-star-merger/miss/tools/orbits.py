"""The tables of ../README.md from the existing runs: python3 orbits.py   (h5py, numpy, scipy; runs read under ~/runs, see runs.py)"""
import json, os
from scipy.signal import savgol_filter
from runs import *

np.set_printoptions(linewidth=180, suppress=True, precision=3)
HERE = os.path.dirname(os.path.abspath(__file__))
COOK = json.load(open(os.path.join(HERE, "../cook_curves.json")))


def definitions():
    print("merger time ms, frequency Hz, amplitude by definition")
    for n in RUNS:
        for lab, kw in {"fixed method": {}, "r = 300": dict(r=300.), "r = 200": dict(r=200.), "r = 100": dict(r=100.), "cut-off 0.5": dict(cut=.5),
                        "cut-off 1": dict(cut=1.), "3.030 in r*": dict(m_r=MBIN), "coordinate r in r*": dict(coord=True)}.items():
            um, am, om = merger(*strain(n, **kw)); print(f"  {n:8s} {lab:20s} {um * MS:.3f} {om * HZ:.0f} {am / MBIN:.4f}")


def angular(name, T):
    t, s, p = tracks(name); s, p = CubicSpline(t, s)(T), CubicSpline(t, p)(T)
    return savgol_filter(s, 25, 3) ** 2 * np.gradient(savgol_filter(p, 25, 3), T)


def parting():
    T = np.arange(0, 1500, 4.); out = [0, 48, 96, 144, 192, 288, 384, 480, 576, 672, 768, 864, 960, 1056, 1152, 1248]; i = [int(x // 4) for x in out]
    b, tb = angular("n128", T), tracks("n128"); print("t", np.array(out))
    for n in RUNS:
        if n == "n128": continue
        t, s, p = tracks(n)
        print(f"{n}: phase - n128 (1e-3 rad)", 1e3 * (np.interp(out, t, p) - np.interp(out, tb[0], tb[2])))
        print(f"{n}: separation - n128 (1e-3)", 1e3 * (np.interp(out, t, s) - np.interp(out, tb[0], tb[1])))
        print(f"{n}: r^2 omega / n128 - 1 (1e-4)", 1e4 * (angular(n, T) / b - 1)[i])


def crossings(t, y, a=.3, b=8.2):
    t, y = np.array(t), np.array(y); s = np.where(y[:-1] * y[1:] < 0)[0]; z = t[s] - y[s] * (t[s + 1] - t[s]) / (y[s + 1] - y[s]); z = z[(z > a) & (z < b)]
    return z[np.concatenate([[True], np.diff(z) > .05])]


def phases():
    """GW phase against our N = 128 at equal retarded time, the published waves through the zero crossings of Re h22; aligned at 1.5 ms."""
    T = np.array([1.5, 2, 3, 4, 5, 6, 6.5, 7]); u, h = strain("n128"); ph = CubicSpline(u * MS, phase(h)); x = np.arange(0, 9, .002)
    k0 = ph(crossings(x, np.cos(ph(x)))[0]); P = {}
    for n in COOK["re"]:
        z = crossings(*COOK["re"][n], b=COOK["merger_ms"][n] + .1); P[n] = CubicSpline(z, k0 + np.pi * np.arange(len(z)) - ph(z))(T)
    for n in ("n64", "n64kd", "n96"):
        u, h = strain(n); v = CubicSpline(u * MS, phase(h))(T) - ph(T); P[n] = v - 2 * np.pi * np.round(v[0] / 2 / np.pi)
    q2 = (64**-2 - 96**-2) / (64**-2 - 128**-2)
    P["gra_n96"] = P["gra_n64"] - np.interp(T, *COOK["dphi"]["gra_n96"]); P["gra_n128"] = P["gra_n64"] - np.interp(T, *COOK["dphi"]["gra_n128_times_Q2"]) / q2
    for p in (2, 3): P[f"gra limit p={p}"] = P["gra_n64"] - (P["gra_n64"] - P["gra_n128"]) / (1 - .5**p)
    for p in (2, 3, 4):
        b = P["n64"] / (2**p - 1); P[f"ours limit (E) p={p}"] = -P["n96"] / ((4 / 3)**p - 1)
    print("phase - our n128 at 1.5 ms (offset), then aligned there; u =", T)
    for n, v in P.items(): print(f"  {n:22s} {v[0]:.3f} ", v - v[0])


def frequencies():
    X = np.array([-1.5, -1, -.5, -.2, -.1, 0, .1]); print("Hz at t - t_merger =", X)
    for n, w in COOK["Momega"].items(): print(f"  {n:12s}", np.round(np.interp(COOK["merger_ms"][n] + X, *w) * HZ / MBIN))
    for n in RUNS:
        for r in (200., 400.):
            u, h = strain(n, r=r); um, am, om = merger(u, h); print(f"  {n:8s} r={r:.0f}", np.round(CubicSpline(u, phase(h)).derivative()(um + X / MS) * HZ))


def flux(n, r):
    E = J = 0
    for l, m in ((2, 2), (2, 1), (3, 3), (3, 2), (4, 4)):
        u, h = strain(n, r=r, l=l, m=m); k = (u > -20) & (u < 2400); uu, hh = u[k], h[k]; dh = CubicSpline(u, h).derivative()(uu)
        c = lambda y: np.concatenate([[0], np.cumsum((y[1:] + y[:-1]) / 2 * np.diff(uu))])
        E = E + c(np.abs(dh)**2) / (8 * np.pi); J = J + c(np.abs(m * np.imag(np.conj(dh) * hh))) / (8 * np.pi)
    return uu, E, J


def binding():
    JJ = np.array([3.8, 3.75, 3.7, 3.65, 3.6, 3.55]); print("binding energy at j =", JJ, "; j at the merger")
    for n, (j, e) in COOK["Eb"].items(): print(f"  {n:12s}", np.round(np.interp(JJ, j[::-1], e[::-1]), 5), COOK["j_merger"][n])
    for n in ("n64kd", "n96", "n128"):
        for r in (200., 400.):
            u, E, J = flux(n, r); j = (8.83542 - J) / (MBIN**2 / 4); e = ((MADM - E) / MBIN - 1) * 4; um = merger(*strain(n, r=r))[0]
            print(f"  {n:6s} r={r:.0f}", np.round(np.interp(JJ, j[::-1], e[::-1]), 5), round(float(np.interp(um, u, j)), 4), "J radiated by u = 400, 1000:", np.round(np.interp([400, 1000], u, J), 4))


if __name__ == "__main__":
    definitions(); parting(); phases(); frequencies(); binding()
