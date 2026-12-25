"""Judge of PLAN.md. Reads the output of gpu/examples/stationary_trumpet.rs; needs numpy and h5py.
    python3 -I judge.py check FOLDER      criteria a and b from the runs low, medium and high; reported numbers, also of the run coarse if it is there
    python3 -I judge.py edges FOLDER      the comparison of the two edges from the runs near-default and near-plain; no pass or fail
`check` ends with 0 if both criteria are met, 1 if one is missed; both end with 2 if something needed is not there (no verdict).

The axis. The hole lies half a finest cell off the grid in x, y and z. The measures take the points with y = z = 0, which on every box are the
nearest ones to the line through the hole along x (on the finest box four lines are equally near; this is the one all boxes share). They lie 0.71
finest cells beside that line. So r is the true distance of a point from the hole, sqrt((x - x_h)^2 + 2 (h/2)^2), and every exact value is taken at
that r. The exact conformal metric is flat, so gt_xx = 1 holds there as on the line.
Each radius is taken from the finest box that has it, without the four points next to each face of a box.
Values between points: the difference from the exact slice is interpolated (cubic, four points), not the value, so the exact slice gives no error.
Both sides of the hole are used: the largest of both, or the mean of both."""
import math
import os
import sys
import tomllib

import numpy as np

ALLOWED, ORDER = 0.0012, 3.0                    # criteria a and b
HORIZON, FAR = 0.83, 100.0                      # the axis of criterion a, in M
END, MEAN = 50.0, (300.0, 400.0)
MARGIN = 4                                      # points next to a face of a box that are not used
FLOOR = 1e-5                                    # the edges: a smaller difference does not count
C2 = (3 + math.sqrt(10)) ** 3 * math.exp(3 - math.sqrt(10)) / 128
FIELDS = ("alpha", "chi", "K", "gt_xx", "gt_xy", "gt_xz", "gt_yy", "gt_yz", "gt_zz")


class Missing(Exception):
    pass


# --- the exact slice (Hannam et al. 2008, Eqs. 34, 39, 43 and 51 to 58; mass 1), written apart from the program of the initial data ---------------
def lapse(s):
    """The larger solution of a^2 = 1 - 2 s + C^2 e^a s^4, s = 1/R, for R > 1.6: Newton from above."""
    a = np.ones_like(s)
    for _ in range(80):
        e = C2 * np.exp(a) * s**4
        step = (a * a - 1 + 2 * s - e) / (2 * a - e)
        a = a - step
        if np.abs(step).max() < 1e-15:
            break
    return a


NODES, WEIGHTS = np.polynomial.legendre.leggauss(80)


def isotropic(R):
    """r(R) = R exp(-int_0^{1/R} (1/a - 1)/s ds), so that r/R tends to 1 far away."""
    s = 0.5 / R[:, None] * (1 + NODES)
    a = lapse(s)
    return R * np.exp(-0.5 / R * ((2 - C2 * np.exp(a) * s**3) / (a * (1 + a)) @ WEIGHTS))


def exact(r):
    """(lapse, areal radius, K) at isotropic radii of 0.5 or more."""
    r = np.atleast_1d(np.asarray(r, float))
    if r.min() < 0.499:
        raise ValueError("the exact slice is only wanted outside r = 0.5")
    R = r + 1 + 0.25 / r
    for _ in range(40):                          # Newton: d ln r/dR = 1/(a R)
        off = np.log(isotropic(R) / r)
        R = np.maximum(R - off * lapse(1 / R) * R, 1.6)
        if np.abs(off).max() < 1e-14:
            break
    a = lapse(1 / R)
    b2 = C2 * np.exp(a) / R**4
    return a, R, np.sqrt(b2) * (1 / R - 2 * b2) / (R * (2 * a - b2))      # K = b a'/2


R_HORIZON = float(isotropic(np.array([2.0]))[0])
LAPSE_HORIZON, _, K_HORIZON = (float(v[0]) for v in exact(R_HORIZON))


# --- the runs ------------------------------------------------------------------------------------------------------------------------------------
class Run:
    """The outputs of one run on the axis."""

    def __init__(self, folder, name, end):
        import h5py
        self.h5py, self.name = h5py, name
        self.path = os.path.join(folder, name)
        if not os.path.exists(self.path + ".h5"):
            raise Missing(f"{self.path}.h5 is not there")
        with h5py.File(self.path + ".h5", "r") as f:
            text = {k: (v.decode() if isinstance(v, bytes) else str(v)) for k, v in f.attrs.items()}
            if "result" not in text:
                raise Missing(f"{name} has not ended")
            self.result, self.commit = text["result"], text.get("git_commit", "unknown")
            self.times = np.atleast_1d(f["fields/t"][...])
            self.blocks = {c: np.atleast_1d(f["fields_blocks/" + c][...]) for c in ("output", "level", "box", "x0", "y0", "z0", "dx", "nx", "ny", "nz")}
        self.hole = np.array(tomllib.loads(text["run_file"])["initial_data"]["position"], float)
        self.cache = {}
        last = self.times[-1] if len(self.times) else -1.0
        # a run that breaks off, or whose last output is not finite
        self.whole = self.result.startswith("completed") and last >= end - 1e-9
        if self.whole:
            self.whole = all(np.all(np.isfinite(self.axis(len(self.times) - 1)[c])) for c in FIELDS)
        self.ended = f"{self.result}; last output at t = {last:g}M"

    def first_after(self, t):
        return int(np.argmax(self.times >= t - 1e-9))

    def axis(self, k):
        """Output k: x, r, the exact slice there, and the fields, ordered along x; for r of 0.5 or more."""
        b = self.blocks
        rows = [i for i in np.flatnonzero(b["output"].astype(int) == k)]
        rows.sort(key=lambda i: -b["level"][i])
        parts, covered = [], 0.0
        with self.h5py.File(f"{self.path}_fields/{k:06d}.h5", "r") as f:
            for i in rows:                       # the finest box first
                h = b["dx"][i]
                x = b["x0"][i] + h * np.arange(int(b["nx"][i]))
                y = b["y0"][i] + h * np.arange(int(b["ny"][i]))
                iy = int(np.argmin(np.abs(y)))
                if abs(y[iy]) > 1e-9 or abs(b["z0"][i]) > 1e-9:
                    raise Missing(f"{self.name}: level {b['level'][i]:.0f} has no points with y = z = 0")
                inside = np.zeros(len(x), bool)
                inside[MARGIN:len(x) - MARGIN] = True
                inside &= np.abs(x) > covered
                covered = max(covered, np.abs(x[MARGIN:len(x) - MARGIN]).max())
                group = f[f"level{int(b['level'][i])}_box{int(b['box'][i])}"]
                d = {c: group[c][0, iy, :][inside] for c in FIELDS}
                d["x"] = x[inside]
                parts.append(d)
        d = {c: np.concatenate([p[c] for p in parts]) for c in parts[0]}
        o = np.argsort(d["x"])
        d = {c: v[o] for c, v in d.items()}
        n = np.stack([d["x"] - self.hole[0], 0 * d["x"] - self.hole[1], 0 * d["x"] - self.hole[2]])
        d["r"] = np.sqrt((n**2).sum(0))
        keep = d["r"] >= 0.5
        d = {c: v[keep] for c, v in d.items()}
        n = n[:, keep] / d["r"]
        key = d["x"].tobytes()
        if key not in self.cache:
            self.cache[key] = exact(d["r"])
        d["alpha0"], d["areal0"], d["K0"] = self.cache[key]
        radial = (d["gt_xx"] * n[0] ** 2 + d["gt_yy"] * n[1] ** 2 + d["gt_zz"] * n[2] ** 2
                  + 2 * (d["gt_xy"] * n[0] * n[1] + d["gt_xz"] * n[0] * n[2] + d["gt_yz"] * n[1] * n[2]))
        across = 0.5 * (d["gt_xx"] + d["gt_yy"] + d["gt_zz"] - radial)
        with np.errstate(all="ignore"):
            d["areal"] = d["r"] * np.sqrt(across / d["chi"])
        return d


def largest(d, lo, hi):
    """The largest |gt_xx - 1| for lo <= r <= hi, and its r."""
    m = (d["r"] >= lo) & (d["r"] <= hi)
    e = np.abs(d["gt_xx"][m] - 1)
    if not np.all(np.isfinite(e)):
        return math.nan, math.nan
    return float(e.max()), float(d["r"][m][np.argmax(e)])


def sides(d):
    for side in (d["x"] < 0, d["x"] > 0):
        o = np.argsort(d["r"][side])
        yield {c: v[side][o] for c, v in d.items()}


def between(d, name, r):
    """Field `name` at the radius r of one side: the exact value and a cubic through the differences from it at the four nearest points."""
    j = int(np.clip(np.searchsorted(d["r"], r) - 2, 0, len(d["r"]) - 4))
    x, y = d["r"][j:j + 4], (d[name] - d[name + "0"])[j:j + 4]
    v = sum(y[i] * math.prod((r - x[k]) / (x[i] - x[k]) for k in range(4) if k != i) for i in range(4))
    return float(exact(r)[("alpha", "areal", "K").index(name)][0] + v)


def horizon(d):
    """(r, lapse, K) where the areal radius is 2, the mean of both sides; nan where there is no such place outside r = 0.5."""
    found = []
    for s in sides(d):
        inner = np.flatnonzero((s["areal"][:-1] < 2) & (s["areal"][1:] >= 2))
        if len(inner) == 0:
            return (math.nan,) * 3
        lo, hi = s["r"][inner[-1]], s["r"][inner[-1] + 1]
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            lo, hi = (mid, hi) if between(s, "areal", mid) < 2 else (lo, mid)
            if hi - lo < 1e-12:
                break
        found.append((lo, between(s, "alpha", lo), between(s, "K", lo)))
    return tuple(float(v) for v in np.mean(found, 0))


# --- the check -----------------------------------------------------------------------------------------------------------------------------------
def describe(run, k):
    d = run.axis(k)
    e, at = largest(d, HORIZON, FAR)
    inner, inner_at = largest(d, 0.5, FAR)
    r, a, K = horizon(d)
    out = [f"run {run.name}, t = {run.times[k]:g}M: largest |gt_xx - 1| {100 * e:.5f} % at r = {at:.2f}M; from r = 0.5M {100 * inner:.5f} % at {inner_at:.2f}M",
           f"run {run.name}, t = {run.times[k]:g}M: R = 2M at r = {r:.7f}M ({100 * (r / R_HORIZON - 1):+.5f} %), lapse there {a:.7f} ({a - LAPSE_HORIZON:+.2e}), K {K:.7f} ({K - K_HORIZON:+.2e})"]
    for lo, what in ((HORIZON, "0.83M"), (0.5, "0.5M")):
        m = (d["r"] >= lo) & (d["r"] <= FAR)
        off = [np.abs(d["alpha"] - d["alpha0"])[m].max(), np.abs(d["K"] - d["K0"])[m].max(), np.abs(d["chi"] * d["areal0"] ** 2 / d["r"] ** 2 - 1)[m].max()]
        out.append(f"run {run.name}, t = {run.times[k]:g}M, from r = {what} to 100M: largest change of the lapse {off[0]:.2e}, of K {off[1]:.2e}/M, of chi {100 * off[2]:.5f} %")
    return out


def check(folder):
    lines, size = [], {}
    runs = {name: Run(folder, name, END) for name in ("low", "medium", "high")}
    if os.path.exists(os.path.join(folder, "coarse.h5")):
        runs["coarse"] = Run(folder, "coarse", END)
    else:
        lines.append(("the run coarse is not there", None))
    for name, run in runs.items():
        lines.append((f"run {name}: {run.ended}; commit {run.commit}", None))
        if not run.whole:
            if name != "coarse":
                lines.append((f"a: run {name} breaks off", False))
            continue
        k = run.first_after(END)
        size[name] = largest(run.axis(k), HORIZON, FAR)[0]
        for i in range(len(run.times)):
            lines += [(text, None) for text in describe(run, i)]
    if "low" in size:
        lines.append((f"a: run low: largest |gt_xx - 1| on the axis from r = 0.83M to 100M: {100 * size['low']:.5f} %, allowed {100 * ALLOWED:.2f} %", size["low"] <= ALLOWED))
    for p, q in (("low", "medium"), ("medium", "high"), ("coarse", "low")):
        if p in size and q in size:
            ratio = {"low": 1.5, "medium": 4 / 3, "coarse": 2.0}[p]
            lines.append((f"order from {p} to {q}: {math.log(size[p] / size[q], ratio):.2f}", None))
    if "low" in size and "high" in size:
        order = math.log2(size["low"] / size["high"])
        lines.append((f"b: order from low to high: {order:.2f}, wanted {ORDER:g}", order >= ORDER))
    else:
        lines.append(("b: no order, a run breaks off", False))
    return lines


# --- the two edges -------------------------------------------------------------------------------------------------------------------------------
FIVE = ("lapse at r = 40M", "lapse where R = 2M", "K where R = 2M", "coordinate radius of R = 2M", "largest |gt_xx - 1| from 0.83M to 40M")


def five(d):
    r, a, K = horizon(d)
    return [float(np.mean([between(s, "alpha", 40.0) for s in sides(d)])), a, K, r, largest(d, HORIZON, 40.0)[0]]


def changes(run):
    """|mean over 300 to 400M - exact value| of the five; None if the run breaks off."""
    if not run.whole:
        return None
    ks = [k for k, t in enumerate(run.times) if MEAN[0] - 1e-9 <= t <= MEAN[1] + 0.5]        # (the last output is at the first step after 400M)
    if len(ks) < 5:
        raise Missing(f"{run.name}: only {len(ks)} outputs from 300 to 400M")
    mean = np.mean([five(run.axis(k)) for k in ks], 0)
    return np.abs(mean - [float(exact(40.0)[0][0]), LAPSE_HORIZON, K_HORIZON, R_HORIZON, 0.0])


def counts(default, plain):
    """Which edge one number speaks for: "plain", "default" or None."""
    default, plain = (v if math.isfinite(v) else math.inf for v in (default, plain))
    small, big = min(default, plain), max(default, plain)
    if default == plain or big <= FLOOR or small > 0.5 * big:
        return None
    return "plain" if plain < default else "default"


def edges(folder):
    runs = [Run(folder, name, MEAN[1]) for name in ("near-default", "near-plain")]
    default, plain = (changes(run) for run in runs)
    lines = [(f"run {run.name}: {run.ended}; commit {run.commit}", None) for run in runs]
    if default is None or plain is None:                     # a run that breaks off counts against its edge
        speaks = [e for e, v in (("plain", default), ("default", plain)) if v is None]
        lines.append(("a run breaks off, which counts against its edge", None))
    else:
        speaks = [counts(p, q) for p, q in zip(default, plain)]
        for what, p, q, s in zip(FIVE, default, plain, speaks):
            lines.append((f"{what}: change {p:.3e} with the default, {q:.3e} with plain Sommerfeld; " + ("does not count" if s is None else f"counts for {s}"), None))
    speaks = {s for s in speaks if s}
    verdict = {("plain",): "plain Sommerfeld is better for one hole", ("default",): "the default is better for one hole"}.get(tuple(speaks), "mixed")
    return lines + [("the two edges: " + verdict, None)]


def main(argv):
    if len(argv) != 2 or argv[0] not in ("check", "edges"):
        print(__doc__)
        return 2
    try:
        lines = {"check": check, "edges": edges}[argv[0]](argv[1])
    except (Missing, KeyError, OSError) as e:
        print(f"{argv[0]}: no verdict: {e}")
        return 2
    for text, ok in lines:
        print(f"{'reported' if ok is None else 'met     ' if ok else 'MISSED  '} {text}")
    if argv[0] == "edges":
        return 0
    passed = all(ok is None or bool(ok) for _, ok in lines)
    print(f"check: {'passed' if passed else 'failed'}")
    return 0 if passed else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
