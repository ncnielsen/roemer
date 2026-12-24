#!/usr/bin/env python3
"""Where, when and how two runs part (README.md beside this file).

    python3 -I tracer.py states FOLDER_A FOLDER_B       two series of states
    python3 -I tracer.py lines A.csv B.csv              two series of lines: a column t and any others
    python3 -I tracer.py rates FOLDER_A RATES_B.state   two rates of the same state; FOLDER_A also holds the terms of A

Prints one page; --json FILE also writes what it found. A is the reference: sizes are taken from it."""
import csv
import glob
import json
import os
import sys
import tomllib

import numpy as np

LEVELS = (1e-10, 1e-8, 1e-6, 1e-4)
FLOOR = 1e-12  # of a field's size: below it a difference may be rounding, and no law is fitted
# fields of one kind have one size: a component that is zero has none of its own
GROUPS = {"metric": ("chi", "gt_"), "gauge": ("alpha", "beta_"), "curvature": ("K_hat", "At_", "Theta", "Gamt_")}


class Refused(Exception):
    pass


# --- reading ----------------------------------------------------------------------------------------------------
def read(path):
    """Header and values [ix, iy, iz, field] of a state file."""
    with open(path, "rb") as f:
        if f.readline() != b"trace-state 1\n":
            raise Refused(f"{path}: not a trace-state 1 file")
        head = tomllib.loads(f.read(int(f.readline())).decode())
        v = np.frombuffer(f.read(), dtype="<f8")
    shape = (*head["points"], len(head["fields"]))
    if v.size != np.prod(shape):
        raise Refused(f"{path}: {v.size} numbers for {shape}")
    return head, v.reshape(shape)


def same_points(a, b, what):
    for k in ("points", "spacing", "first"):
        if not np.allclose(a[k], b[k], rtol=1e-12, atol=1e-9 * a["spacing"][0]):
            raise Refused(f"{what}: {k} differ: {a[k]} and {b[k]}. The tracer interpolates nothing")
    if a["units"] != b["units"]:
        raise Refused(f"{what}: units differ")


def sizes(fields, largest):
    """The size of every field: the largest value of its group in the reference; its own where it is in no group."""
    out = np.array(largest, dtype=float)
    for members in GROUPS.values():
        inside = [i for i, f in enumerate(fields) if any(f == m or (m.endswith("_") and f.startswith(m)) for m in members)]
        if inside:
            out[inside] = max(largest[i] for i in inside)
    return out


class Series:
    """times, fields, difference[t, point, field] in units of the fields' sizes, and where the points are."""

    def __init__(self, times, fields, diff, equal, head=None, left_out=(), ledgers=None):
        self.t, self.fields, self.d, self.equal, self.head = np.array(times), fields, diff, equal, head
        self.left_out, self.ledgers = left_out, ledgers or []


def states(folder_a, folder_b):
    def index(folder):
        out = {}
        for p in sorted(glob.glob(os.path.join(folder, "*.state"))):
            head, _ = read_head(p)
            if head["kind"] == "state":
                out[p] = head["time"]
        return out

    a, b = index(folder_a), index(folder_b)
    if not a or not b:
        raise Refused("no states in one of the folders")
    pairs, tb = [], np.array(list(b.values()))
    for p, t in sorted(a.items(), key=lambda x: x[1]):
        k = int(np.argmin(np.abs(tb - t)))
        if abs(tb[k] - t) <= 1e-9 * max(1.0, abs(t)):
            pairs.append((t, p, list(b)[k]))
    if len(pairs) < 2:
        raise Refused("fewer than two common times")
    times, diff, equal, largest, ledgers, first = [], [], True, 0.0, [], None
    for t, p, q in pairs:
        (ha, va), (hb, vb) = read(p), read(q)
        same_points(ha, hb, f"t = {t}")
        common = [f for f in ha["fields"] if f in hb["fields"]]
        if first is None:
            first, fields, left = ha, common, sorted(set(ha["fields"]) ^ set(hb["fields"]))
        ia, ib = [ha["fields"].index(f) for f in fields], [hb["fields"].index(f) for f in fields]
        x, y = va[..., ia].reshape(-1, len(fields)), vb[..., ib].reshape(-1, len(fields))
        if not (np.isfinite(x).all() and np.isfinite(y).all()):
            raise Refused(f"t = {t}: values that are not finite; give the states before that")
        equal &= bool(np.array_equal(x.view(np.uint64) if x.flags.c_contiguous else np.ascontiguousarray(x).view(np.uint64), np.ascontiguousarray(y).view(np.uint64)))
        times.append(t)
        diff.append(y - x)
        largest = np.maximum(largest, np.abs(x).max(0))
        ledgers.append((ha.get("ledger", {}), hb.get("ledger", {})))
    size = sizes(fields, largest)
    if (size == 0).any():
        size = np.where(size == 0, 1.0, size)
    s = Series(times, fields, np.array(diff) / size, equal, first, left, ledgers)
    s.missed = max(len(a), len(b)) - len(pairs)
    return s


def read_head(path):
    with open(path, "rb") as f:
        if f.readline() != b"trace-state 1\n":
            raise Refused(f"{path}: not a trace-state 1 file")
        return tomllib.loads(f.read(int(f.readline())).decode()), None


def lines(file_a, file_b):
    def table(p):
        with open(p) as f:
            rows = list(csv.reader(line for line in f if line.strip() and not line.startswith("#")))
        return [c.strip() for c in rows[0]], np.array(rows[1:], dtype=float)

    (na, a), (nb, b) = table(file_a), table(file_b)
    if "t" not in na or "t" not in nb:
        raise Refused("both files need a column t")
    common = [c for c in na if c in nb and c != "t"]
    ta, tb = a[:, na.index("t")], b[:, nb.index("t")]
    k = [(i, int(np.argmin(np.abs(tb - t)))) for i, t in enumerate(ta)]
    k = [(i, j) for i, j in k if abs(tb[j] - ta[i]) <= 1e-9 * max(1.0, abs(ta[i]))]
    if len(k) < 2:
        raise Refused("fewer than two common times")
    x = np.array([[a[i, na.index(c)] for c in common] for i, _ in k])
    y = np.array([[b[j, nb.index(c)] for c in common] for _, j in k])
    good = np.isfinite(x).all(1) & np.isfinite(y).all(1)
    if not good.all():                                                      # up to the first line that is not finite
        cut = int(np.argmin(good))
        x, y, k = x[:cut], y[:cut], k[:cut]
    size = np.abs(x).max(0)
    s = Series([ta[i] for i, _ in k], common, ((y - x) / np.where(size == 0, 1, size))[:, None, :], bool(np.array_equal(x, y)), None, sorted(set(na) ^ set(nb)))
    s.missed = max(len(a), len(b)) - len(k)
    return s


# --- place ------------------------------------------------------------------------------------------------------
def where(s, p):
    if s.head is None:
        return None
    q = np.unravel_index(p, s.head["points"])
    return {"index": [int(i) for i in q], "x": [round(float(s.head["first"][a] + q[a] * s.head["spacing"][a]), 12) for a in range(3)]}


def depth(head):
    """How many points lie between a point and the nearest open face; None for a periodic grid."""
    if head is None or head["boundary"] == "periodic":
        return None
    q = np.indices(head["points"]).reshape(3, -1)
    n = np.array(head["points"])[:, None]
    return np.minimum(q, n - 1 - q).min(0)


def place(s, e):
    """What the points with at least a tenth of the largest value of e[point] have in common."""
    if s.head is None:
        return "lines have no place", None
    far = e >= 0.1 * e.max()
    if far.sum() == 1:
        return "one point", 1
    d = depth(s.head)
    if d is not None and d[far].max() <= s.head["boundary_layers"] + 1:
        return "the outer edge", int(far.sum())
    if far.sum() >= 0.25 * e.size:
        return "spread over the grid", int(far.sum())
    return "a part of the grid", int(far.sum())


# --- shape ------------------------------------------------------------------------------------------------------
def line_fit(x, y, weight=None):
    """Slope of y = m x + c and the root mean square of what is left."""
    w = np.ones_like(x) if weight is None else weight
    m, c = np.polyfit(x, y, 1, w=np.sqrt(w))
    return float(m), float(np.sqrt(np.average((y - m * x - c)**2, weights=w)))


def law(t, d):
    """One law for differences d at times t after the start: a power of time, an exponential, or not decided."""
    if len(t) < 8:
        return {"shape": "not decided", "why": f"only {len(t)} saved times to fit"}
    w = np.gradient(np.log(t))                                             # every stretch of log t counts the same, not every saved time
    power, left_p = line_fit(np.log(t), np.log(d), w)
    rate, left_e = line_fit(t, np.log(d), w)
    out = {"power": power, "rate": rate, "left_power": left_p, "left_exponential": left_e, "from": float(t[0]), "to": float(t[-1])}
    if d.max() < 3 * d.min():
        return {**out, "shape": "not decided", "why": "the difference changes by less than a factor 3"}
    if left_p <= 0.5 * left_e and left_p < 0.35 and t[-1] >= 3 * t[0]:
        # the leading power p of t^p (1 + b t + ...): the course of the run bends every law sooner or later
        columns = np.stack([np.ones_like(t), np.log(t), t], 1) * np.sqrt(w)[:, None]
        lead = float(np.linalg.lstsq(columns, np.log(d) * np.sqrt(w), rcond=None)[0][1])
        return {**out, "shape": "power of time", "leading_power": lead}
    if left_e <= 0.5 * left_p and left_e < 0.35:
        return {**out, "shape": "exponential"}
    return {**out, "shape": "not decided", "why": "neither a power nor an exponential fits clearly better"}


def growth(t, d, start):
    """The law at first (eight saved times and at least a factor 8 in time) and the law of the whole. From where the difference is above rounding
    and ten times what it was at the start, to a tenth of the field's size. Times count from the start."""
    keep = (t > start) & (d > max(FLOOR, 10 * d[0])) & (d < 0.1)
    if not keep.any():
        return law(t[:0], d[:0])
    first = int(np.argmax(keep))
    keep[:first] = False
    t, d = t[keep] - start, d[keep]
    n = max(8, int((t <= 8.001 * t[0]).sum()))
    return {**law(t[:n], d[:n]), "whole": law(t, d) if len(t) > n else None}


def jumps(s):
    """Values that leave the smooth course of the saved times before: ten times further from the parabola through the last three than that field was
    at any of the three times before. Not seen in the first five intervals, nor within four intervals after another one."""
    out, last = [], -9
    if len(s.t) < 7 or np.ptp(np.diff(s.t)) > 1e-6 * s.t[-1]:
        return out
    off = s.d[3:] - 3 * s.d[2:-1] + 3 * s.d[1:-2] - s.d[:-3]               # off[k] belongs to the time k + 3
    most = np.abs(off).max(1)                                              # [time, field]
    for k in range(3, len(most)):
        before = most[k - 3:k].max(0)
        hit = np.nonzero((most[k] > LEVELS[0]) & (most[k] > 10 * before))[0]
        if len(hit) == 0 or k <= last + 4:
            continue
        last, n = k, k + 3
        f = int(hit[most[k, hit].argmax()])
        p = int(np.abs(off[k, :, f]).argmax())
        after = np.abs(s.d[n:] - 3 * s.d[n - 1] + 3 * s.d[n - 2] - s.d[n - 3]).max((1, 2)) if n + 4 <= len(s.t) else np.zeros(0)
        steady = len(after) >= 4 and all(abs(after[i] / after[0] / (i + 1) - 1) < 0.15 for i in range(1, 4))
        out.append({"after": float(s.t[n - 1]), "until": float(s.t[n]), "field": s.fields[f], "point": where(s, p), "size": float(off[k, p, f]), "k": n,
                    "place": place(s, np.abs(off[k]).max(1))[0], "kind": "sudden start of a steady growth" if steady else "jump"})
    return out


def delay(t, near, far):
    """By how much the course `far` is late against `near`, whatever its height; and what is left of it then."""
    best = (np.inf, 0.0)
    for late in np.linspace(0, t[-1] - t[0], 40 * (len(t) - 1) + 1):
        moved = np.interp(t - late, t, near, left=0.0)
        square = (moved**2).sum()
        if square > 0:
            left = np.sqrt(((far - (far * moved).sum() / square * moved)**2).sum() / (far**2).sum())
            best = min(best, (left, late))
    return best[1], best[0]


def inward(s):
    """The speed of a front from the open faces: each layer's largest difference in the course of time, against that of the outermost one that
    follows the equations. No level enters: a low one sees the grid's fore-runners, and the speed would depend on the size of the difference."""
    d = depth(s.head)
    if d is None or len(s.t) < 8:
        return None
    layer = d - s.head["boundary_layers"]
    e = np.abs(s.d).max(2)
    course = [e[:, layer == q].max(1) for q in range(int(layer.max()) + 1)]
    if course[0].max() < 100 * LEVELS[0]:
        return None
    x, late = [], []
    for q in range(1, len(course)):
        if course[q].max() < 1e-3 * course[0].max():
            break
        by, left = delay(s.t, course[0], course[q])
        if left > 0.35:
            break
        x.append(q * s.head["spacing"][0])
        late.append(by)
    if len(x) < 4 or np.ptp(late) == 0:
        return None
    slope, _ = line_fit(np.array(x), np.array(late))
    fit = np.corrcoef(x, late)[0, 1] ** 2
    if slope <= 0 or fit < 0.95:
        return None
    return {"speed": 1 / slope, "layers": len(x), "fit": float(fit)}


# --- one comparison ---------------------------------------------------------------------------------------------
def trace(s):
    e = np.abs(s.d)
    top = e.reshape(len(s.t), -1).max(1)
    out = {"identical": s.equal, "largest": float(top.max()), "times": [float(s.t[0]), float(s.t[-1]), len(s.t)], "left_out": list(s.left_out), "missed": s.missed, "levels": [], "jumps": [], "place": None, "shape": None}
    if s.equal:
        return out
    k = int(top.argmax())
    p, f = np.unravel_index(int(e[k].argmax()), e.shape[1:])
    out["largest_at"] = {"t": float(s.t[k]), "field": s.fields[f], "point": where(s, p)}
    for level in LEVELS:
        hit = np.nonzero(top >= level)[0]
        if len(hit) == 0:
            break
        k = int(hit[0])
        p, f = np.unravel_index(int(e[k].argmax()), e.shape[1:])
        also = [s.fields[i] for i in np.nonzero(e[k].max(0) >= level)[0]]
        out["levels"].append({"level": level, "after": float(s.t[k - 1]) if k else None, "t": float(s.t[k]), "field": s.fields[f], "fields": also, "point": where(s, p), "place": place(s, e[k].max(1))[0]})
    if not out["levels"]:
        return out
    k = int(np.nonzero(top >= LEVELS[0])[0][0])
    out["place"], out["points"] = place(s, e[k].max(1))
    out["jumps"] = jumps(s)
    if k == 0:
        rms = np.sqrt((s.d**2).mean((1, 2)))
        out["shape"] = {"shape": "there from the start", "then": growth(s.t, rms, s.t[0]) if top.max() > 3 * top[0] else None}
        return out
    first_jump = out["jumps"][0]["k"] if out["jumps"] else len(s.t)
    rms = np.sqrt((s.d**2).mean((1, 2)))
    rms = rms * (top[-1] / rms[-1])                                        # the root mean square, on the scale of the largest value: it breathes less
    if first_jump <= k:
        out["shape"] = {"shape": out["jumps"][0]["kind"]}
        return out
    front = inward(s) if out["place"] == "the outer edge" else None
    if front:
        out["shape"] = {"shape": "inward from the edge", **front}
    else:
        out["shape"] = growth(s.t[:first_jump], rms[:first_jump], s.t[0])
    return out


def ledgers(s):
    names = [n for n in (s.ledgers[0][0] if s.ledgers else {}) if all(n in a and n in b for a, b in s.ledgers)]
    out = []
    for n in names:
        a, b = (np.array([q[i][n] for q in s.ledgers], dtype=float) for i in (0, 1))
        size = np.nanmax(np.abs(a))
        if not np.isfinite(size) or size < 1e-12:
            out.append({"name": n, "note": "zero to rounding in A", "size": float(size)})
            continue
        d = np.abs(b - a) / size
        first = {level: float(s.t[np.nonzero(d >= level)[0][0]]) for level in LEVELS if (d >= level).any()}
        out.append({"name": n, "size": float(size), "first": first, "end": float((b - a)[-1] / size)})
    return sorted(out, key=lambda q: min(q.get("first", {}).values(), default=1e99))


def rates(folder, other):
    """Which term, times which factor, is the difference of two rates of the same state."""
    (ha, a), (hb, b) = read(os.path.join(folder, "rates.state")), read(other)
    same_points(ha, hb, "rates")
    if abs(ha["time"] - hb["time"]) > 1e-9 * max(1, abs(ha["time"])):
        raise Refused("the rates belong to different times")
    fields = [f for f in ha["fields"] if f in hb["fields"]]
    pick = lambda h, v: v[..., [h["fields"].index(f) for f in fields]].reshape(-1, len(fields))
    a, b = pick(ha, a), pick(hb, b)
    size = sizes(fields, np.abs(a).max(0))
    size = np.where(size == 0, 1, size)
    d = (b - a) / size
    out = {"time": ha["time"], "largest": float(np.abs(d).max()), "term": None, "left_out": sorted(set(ha["fields"]) ^ set(hb["fields"]))}
    floor = 1e-14 * np.sqrt((a / size)**2).max()
    if np.abs(d).max() <= floor:
        out["verdict"] = "the rates are the same" + (", bit for bit" if np.array_equal(a, b) else " to rounding")
        return out
    layer = depth(ha)
    if layer is not None and np.abs(d[layer >= ha["boundary_layers"]]).max() <= floor:
        out.update(term="outer_boundary", verdict="only in the outer layers: the boundary condition")
        return out
    rows = []
    for p in sorted(glob.glob(os.path.join(folder, "term_*.state"))):
        h, v = read(p)
        v = pick(h, v) / size
        if not v.any():
            continue
        c = float((d * v).sum() / (v * v).sum())
        rows.append({"term": h["term"], "factor": c, "left": float(np.sqrt(((d - c * v)**2).sum() / (d * d).sum()))})
    rows.sort(key=lambda r: r["left"])
    out["terms"] = rows
    if rows and rows[0]["left"] < 0.1 and (len(rows) == 1 or rows[1]["left"] > 3 * rows[0]["left"]):
        out.update(term=rows[0]["term"], factor=rows[0]["factor"], left=rows[0]["left"], verdict="one term")
    else:
        out["verdict"] = "not decided: no single term gives the difference"
    return out


# --- the page ---------------------------------------------------------------------------------------------------
def at(p):
    return "" if p is None else f" at x = ({', '.join(f'{v:g}' for v in p['x'])}), point {tuple(p['index'])}"


def law_text(g):
    if g["shape"] == "power of time":
        return f"power of time, t^{g['power']:.2f}, leading power {g['leading_power']:.2f} (from {g['from']:.4g} to {g['to']:.4g} after the start)"
    if g["shape"] == "exponential":
        return f"exponential, rate {g['rate']:.4g} per unit of time (from {g['from']:.4g} to {g['to']:.4g} after the start)"
    return g["shape"] + (f": {g['why']}" if "why" in g else "") + (f"; as a power {g['power']:.2f}, as an exponential {g['rate']:.3g}" if "power" in g else "")


def page(r, books):
    out = [f"Common times: {r['times'][2]} from {r['times'][0]:g} to {r['times'][1]:g}" + (f"; {r['missed']} without a partner" if r["missed"] else "")]
    if r["left_out"]:
        out.append("Only in one of the two, so not compared: " + ", ".join(r["left_out"]))
    if r["identical"]:
        return out + ["", "NO DIFFERENCE: the same in every bit."]
    out.append(f"Largest difference: {r['largest']:.3g} of the field's size, {r['largest_at']['field']}, t = {r['largest_at']['t']:g}{at(r['largest_at']['point'])}")
    if not r["levels"]:
        return out + ["", "NO DIFFERENCE ABOVE 1e-10."]
    out += ["", "First time above"]
    for v in r["levels"]:
        since = "at the first saved time" if v["after"] is None else f"after t = {v['after']:g}, by {v['t']:g}"
        out.append(f"  {v['level']:.0e}  {since:32} {v['field']}{at(v['point'])}; {v['place']}" + (f"; also {', '.join(f for f in v['fields'] if f != v['field'])}" if 1 < len(v["fields"]) <= 6 else f"; {len(v['fields'])} fields" if len(v["fields"]) > 6 else ""))
    out += ["", f"PLACE   {r['place']}"]
    g = r["shape"]
    if g["shape"] == "inward from the edge":
        text = f"inward from the edge at {g['speed']:.3g} times the speed of light in flat space ({g['layers']} layers)"
    elif "power" in g:
        text = "at first " + law_text(g) + (f"\n        the whole: {law_text(g['whole'])}" if g["whole"] else "")
    else:
        text = law_text(g) + (f"; then {law_text(g['then'])}" if g.get("then") else "")
    out.append(f"SHAPE   {text}")
    for j in r["jumps"][:5]:
        out.append(f"{j['kind'].upper()}   after t = {j['after']:g}, by {j['until']:g}: {j['field']}{at(j['point'])}, by {j['size']:.4g} of the field's size; {j['place']}")
    if len(r["jumps"]) > 5:
        out.append(f"... and {len(r['jumps']) - 5} more")
    if books:
        out += ["", "Ledgers, in the order in which they part (difference in units of A's own largest value)"]
        for b in books:
            if "note" in b:
                out.append(f"  {b['name']:18} {b['note']} ({b['size']:.1e})")
            else:
                out.append(f"  {b['name']:18} " + ("; ".join(f"{k:.0e} by t = {v:g}" for k, v in b["first"].items()) or "never above 1e-10") + f"; at the end {b['end']:+.2e}")
    return out


def rates_page(r):
    out = [f"Rates of one state, t = {r['time']:g}. Largest difference {r['largest']:.3g} of the size of the rates."]
    if r["left_out"]:
        out.append("Only in one of the two, so not compared: " + ", ".join(r["left_out"]))
    out += ["", "PART    " + (f"{r['term']}, times {1 + r['factor']:.9g} (difference {r['factor']:.4g}); left over {100 * r['left']:.2g} %" if "factor" in r else r["verdict"])]
    for t in r.get("terms", []):
        out.append(f"  {t['term']:18} best factor {t['factor']:+.4e}, left over {100 * t['left']:.3g} %")
    return out


def main(argv):
    to_json = None
    if "--json" in argv:
        i = argv.index("--json")
        to_json = argv[i + 1]
        argv = argv[:i] + argv[i + 2:]
    if len(argv) != 3 or argv[0] not in ("states", "lines", "rates"):
        print(__doc__)
        return 2
    try:
        if argv[0] == "rates":
            r = rates(argv[1], argv[2])
            text = rates_page(r)
        else:
            s = {"states": states, "lines": lines}[argv[0]](argv[1], argv[2])
            r = trace(s)
            r["ledgers"] = ledgers(s)
            text = page(r, r["ledgers"])
    except (Refused, OSError, KeyError) as e:
        print(f"refused: {e}")
        return 2
    print("\n".join([f"A: {argv[1]}", f"B: {argv[2]}"] + text))
    if to_json:
        with open(to_json, "w") as f:
            json.dump(r, f, indent=1)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
