"""States in and out of both programs (../ONE_STEP.md, part A).  states.py COMMAND ...
par B2.par OUT.par KEY=VALUE ...               a parameter file with values replaced or added; KEY= takes the line away
seed TEMPLATE.h5 ROEMER.ckpt OUT.h5            a saved state of the Toolkit that holds the state of Roemer's saved state
transplant TEMPLATE.h5 LOADED.h5 OUT.h5        TEMPLATE, which was made with other settings, with the fields of LOADED
bump SAVED.h5 OUT.h5 BOX I J K SIZE            the same with SIZE added to K at one point (I, J, K from the middle)
common LOADED.h5 FOLDER OUT.h5                 the common state: what the Toolkit wrote at once after loading (FOLDER), with the earlier values of LOADED.h5
tobin COMMON.h5 OUT.bin                        the same for the Rust program, at the points that Roemer has
fields ROEMER_FIELDS.h5 OUT.bin                one output of Roemer's observer `fields` for the Rust program, without earlier values
same A.bin B.bin                               do both hold the same numbers?
sameout A B                                    the same question of two folders with the Toolkit's output
Arrays are [x][y][z] everywhere in here, "half" is the number of points from the middle to the end."""
import glob, os, re, shutil, struct, sys
import numpy as np

SYM = "xx xy xz yy yz zz".split(); IJ = "11 12 13 22 23 33".split(); AX = "xyz"
NAMES = ["phi", "chi"] + ["g" + c for c in SYM] + ["A" + c for c in SYM] + ["trK"] + ["G" + a for a in AX] + ["alpha"] + ["b" + a for a in AX]
# the Toolkit's names of the evolved fields, and the places of ours in a point's 22 numbers
THEIRS = {"phi": "phi", "trK": "trK", "alpha": "alpha", **{"g" + c: "gt" + n for c, n in zip(SYM, IJ)}, **{"A" + c: "At" + n for c, n in zip(SYM, IJ)}, **{"G" + a: f"Xt{i + 1}" for i, a in enumerate(AX)}, **{"b" + a: f"beta{i + 1}" for i, a in enumerate(AX)}}
OURS = {"chi": 0, **{"g" + c: 1 + i for i, c in enumerate(SYM)}, "trK": 7, **{"A" + c: 8 + i for i, c in enumerate(SYM)}, **{"G" + a: 15 + i for i, a in enumerate(AX)}, "alpha": 18, **{"b" + a: 19 + i for i, a in enumerate(AX)}}
THETA, NF = 14, 22
MORE = lambda k: 3 if k == 0 else 9  # the Toolkit's points beyond ours at each end


def half(a): return (a.shape[0] - 1) // 2


def crop(a, h):
    d = half(a) - h; assert d >= 0, (a.shape, h)
    return a[d:a.shape[0] - d, d:a.shape[1] - d, d:a.shape[2] - d] if d else a


# ---------------------------------------------------------------- the Rust program's files
def read_bin(p):
    """{"time", "step", "boxes": [{"h", "dt", "values" [x][y][z][field], "earlier" or None}]}"""
    with open(p, "rb") as f:
        assert f.read(8) == b"ONESTEP1", p
        n, nf, step, time = struct.unpack("<QQQd", f.read(32)); heads = [struct.unpack("<QQdd", f.read(32)) for _ in range(n)]; boxes = []
        for m, has, h, dt in heads:
            get = lambda: np.fromfile(f, "<f8", m ** 3 * nf).reshape(m, m, m, nf)
            boxes.append({"h": h, "dt": dt, "values": get(), "earlier": get() if has else None})
        assert not f.read(1), p
    return {"time": time, "step": step, "boxes": boxes}


def write_bin(p, s):
    with open(p + ".part", "wb") as f:
        nf = s["boxes"][0]["values"].shape[3]; f.write(b"ONESTEP1" + struct.pack("<QQQd", len(s["boxes"]), nf, s["step"], s["time"]))
        for b in s["boxes"]: f.write(struct.pack("<QQdd", b["values"].shape[0], b["earlier"] is not None, b["h"], b["dt"]))
        for b in s["boxes"]:
            for v in (b["values"], b["earlier"]):
                if v is not None: np.ascontiguousarray(v, "<f8").tofile(f)
    os.replace(p + ".part", p)


def named(v, rates=False):
    """our 22 numbers a point as fields by name; `phi` is added to a state, not to rates"""
    d = {k: v[..., i] for k, i in OURS.items()}
    return d if rates else {"phi": -0.25 * np.log(d["chi"]), **d}


def packed(d):
    v = np.zeros(d["trK"].shape + (NF,))
    for k, i in OURS.items(): v[..., i] = d[k]
    return v


# ---------------------------------------------------------------- the files of the interface
def write_common(p, time, boxes):
    """boxes: [{"h", "dt", "fields": {...}, "earlier": {...} or None}]"""
    import h5py
    with h5py.File(p + ".part", "w") as f:
        f.attrs["time"] = float(time)
        for k, b in enumerate(boxes):
            g = f.create_group(f"box{k}"); g.attrs["h"] = b["h"]; g.attrs["dt"] = b["dt"]; m = half(b["fields"]["trK"])
            for a in AX: g[a] = b["h"] * np.arange(-m, m + 1)
            for where, d in ((g, b["fields"]), (g.create_group("earlier") if b["earlier"] else None, b["earlier"])):
                if d:
                    for n, v in d.items(): where[n] = np.ascontiguousarray(v, "f8")
    os.replace(p + ".part", p)


def read_common(p, earlier=True):
    import h5py
    with h5py.File(p) as f:
        out = []
        for k in range(len([n for n in f if re.fullmatch(r"box\d+", n)])):
            g = f[f"box{k}"]; get = lambda g: {n: g[n][()] for n in NAMES if n in g}
            out.append({"h": float(g.attrs["h"]), "dt": float(g.attrs["dt"]), "fields": get(g), "earlier": get(g["earlier"]) if earlier and "earlier" in g else None})
        return float(f.attrs["time"]), out


# ---------------------------------------------------------------- the Toolkit's files
KEY = re.compile(r"(\S+) it=(\d+) tl=(\d+)(?: ml=0)?(?: m=0)? rl=(\d+)( c=0)?$")


def index(files):
    """{(variable in small letters with its module, iteration, time level, box): (file, dataset)}"""
    import h5py
    out = {}
    for p in files:
        with h5py.File(p) as f:
            for d in f:
                m = KEY.match(d)
                if m: out[(m[1].lower(), int(m[2]), int(m[3]), int(m[4]))] = (p, d)
                elif " c=" in d: raise SystemExit(f"{p}: {d}: in pieces; run the Toolkit as one process")
    return out


def cube(d):
    """a dataset of the Toolkit as [x][y][z], with its spacing; the last points of an axis may be padding"""
    o, h = np.asarray(d.attrs["origin"], float), np.asarray(d.attrs["delta"], float); m = np.rint(-o / h).astype(int)
    assert abs(-o / h - m).max() < 1e-6 and len(set(m)) == 1 and abs(h / h[0] - 1).max() < 1e-12, (d.name, o, h, "not a whole box about the origin: is the mirror symmetry on?")
    n = 2 * m[0] + 1; assert min(d.shape) >= n, (d.name, d.shape, n)
    return d[:n, :n, :n].transpose(2, 1, 0), float(h[0])


def outputs(folder): return index(sorted(p for p in glob.glob(folder + "/*.h5") if "checkpoint" not in os.path.basename(p)))


def theirs(ix, it, box, tl=0, rates=False):
    """the evolved fields (or their rates) of a box by our names; None if they are not there"""
    import h5py
    out = {}
    for n, v in THEIRS.items():
        at = ix.get((f"ml_bssn::{v}{'rhs' if rates else ''}".lower(), it, tl, box))
        if at is None: return None
        with h5py.File(at[0]) as f: out[n], h = cube(f[at[1]])
    if not rates: out = {"phi": out["phi"], "chi": np.exp(-4 * out["phi"]), **out}
    return out, h


def levels(ix): return 1 + max(k[3] for k in ix if k[0].startswith("ml_bssn::"))


# ---------------------------------------------------------------- from Roemer's saved state to the Toolkit's
def read_checkpoint(p):
    """the sections of a saved state of Roemer (container version 1): {name: bytes}"""
    import zlib
    b = open(p, "rb").read(); assert b[:8] == b"ROEMERCK" and b[-8:-4] == b"END.", p
    assert zlib.crc32(b[:-4]) == struct.unpack("<I", b[-4:])[0], f"{p}: damaged"
    version, n = struct.unpack("<IQ", b[8:20]); assert version == 1; at = 20 + n; out = {"header": b[20:at]}
    while b[at:at + 4] != b"END." or at != len(b) - 8:
        k = struct.unpack("<H", b[at:at + 2])[0]; name = b[at + 2:at + 2 + k].decode(); at += 2 + k; _, kind, n = struct.unpack("<IBQ", b[at:at + 13]); at += 13
        out[name] = np.frombuffer(b, "<f8", n // 8, at) if kind == 0 else b[at:at + n]; at += n + 4
    return out


def roemer_boxes(p):
    """(time, [fields by name of each box], [the same one own step earlier; the finest box has none])"""
    s = read_checkpoint(p); lay = np.frombuffer(s["tree.layout"], "<u8"); at = 1; ns = []
    for _ in range(int(lay[0])):
        assert lay[at] == 1, "one box a level"; ns.append(int(lay[at + 1])); assert not np.any(np.frombuffer(lay[at + 2:at + 5].tobytes(), "<f8")), "boxes about the origin"; at += 6
    size = [n ** 3 * NF for n in ns]; cut = np.split(s["tree.fields"], np.cumsum(size)[:-1]); v = [c.reshape(n, n, n, NF) for c, n in zip(cut, ns)]
    assert all(not b[..., THETA].any() for b in v), "theta is not zero: not a run with BSSN"
    here = list(s["tree.older.present"]); assert here == [0] + [1] * (len(ns) - 1), ("earlier values", here)
    old = np.split(s["tree.older"], np.cumsum(size[:-1])[:-1]); e = [c.reshape(n, n, n, NF) for c, n in zip(old, ns)]
    return float(s["tree.time"][0]), [named(b) for b in v], [named(b) for b in e] + [None]


SIX = np.array([3, -25, 150, 150, -25, 3]) / 256


def refined(parent, m):
    """values of a box of half-width m from its parent's, six points an axis, by Lagrange's formula half way between points"""
    c = half(parent); W = np.zeros((2 * m + 1, 2 * c + 1))
    for i in range(-m, m + 1):
        if i % 2 == 0: W[i + m, i // 2 + c] = 1
        else: W[i + m, (i - 1) // 2 - 2 + c:(i - 1) // 2 + 4 + c] = SIX
    for a in range(3): parent = np.moveaxis(np.tensordot(W, parent, (1, a)), 0, a)
    return parent


def extrapolated(v, more):
    """`more` points on at every end, by the cubic through the last four"""
    for a in range(3):
        for _ in range(more):
            w = np.moveaxis(v, a, 0); v = np.moveaxis(np.concatenate([(4 * w[0] - 6 * w[1] + 4 * w[2] - w[3])[None], w, (4 * w[-1] - 6 * w[-2] + 4 * w[-3] - w[-4])[None]]), 0, a)
    return v


def widened(boxes, halves):
    """our boxes at the Toolkit's points: i of the finer ones beyond ours from the parent, those of the coarsest extrapolated. In phi, as the Toolkit does."""
    out = []
    for k, (b, m) in enumerate(zip(boxes, halves)):
        if b is None: out.append(None); continue
        d = {}
        for n in THEIRS:
            v = b[n]; c = half(v); assert m - c == MORE(k), (k, m, c)
            if k == 0: d[n] = extrapolated(v, m - c)
            else: w = refined(out[-1][n], m); w[m - c:m + c + 1, m - c:m + c + 1, m - c:m + c + 1] = v; d[n] = w
        d["chi"] = np.exp(-4 * d["phi"]); out.append(d)
    return out


def physical(d):
    """the physical metric, curvature, lapse and shift by the names of ADMBase"""
    out = {"alp": d["alpha"]}
    for a in AX: out["beta" + a] = d["b" + a]
    for c in SYM: out["g" + c] = d["g" + c] / d["chi"]; out["k" + c] = (d["A" + c] + d["g" + c] * d["trK"] / 3) / d["chi"]
    return out


def put(f, ix, tl, k, d):
    n = 0
    for name, v in [("ml_bssn::" + THEIRS[q].lower(), d[q]) for q in THEIRS] + [("admbase::" + q, v) for q, v in physical(d).items()]:
        for key in [x for x in ix if x[0] == name and x[2] == tl and x[3] == k]:
            D = f[ix[key][1]]; m = v.shape[0]; assert cube(D)[0].shape == v.shape, (D.name, v.shape); D[:m, :m, :m] = v.transpose(2, 1, 0); n += 1
    return n


def seed(template, saved, out):
    import h5py
    shutil.copy(template, out + ".part"); ix = index([out + ".part"]); L = levels(ix); time, now, before = roemer_boxes(saved); assert len(now) == L, (len(now), L)
    with h5py.File(out + ".part", "r+") as f:
        m = []
        for k in range(L):
            key = next(x for x in ix if x[0] == "ml_bssn::phi" and x[2] == 0 and x[3] == k); m.append(half(cube(f[ix[key][1]])[0]))
        now = widened(now, m); before = widened(before, m); before[-1] = now[-1]  # (no box needs the finest one's)
        for k in range(L):
            a, b, c = (put(f, ix, tl, k, d) for tl, d in ((0, now[k]), (1, before[k]), (2, before[k])))
            assert a == b == c == len(THEIRS) + 16, ("fields replaced at the three time levels", a, b, c)
    os.replace(out + ".part", out); print(f"{out}: Roemer's state at t = {time}, {L} boxes, as the Toolkit's saved state")


def transplant(template, loaded, out):
    import h5py
    shutil.copy(template, out + ".part"); a, b = index([out + ".part"]), index([loaded]); n = 0
    with h5py.File(out + ".part", "r+") as f, h5py.File(loaded) as g:
        for key, (_, d) in b.items():
            if key[0].startswith(("ml_bssn::", "admbase::")):
                assert key in a, (key, "is not in", template); f[a[key][1]][...] = g[d][()]; n += 1
    assert n >= 3 * len(THEIRS) * levels(b), n; os.replace(out + ".part", out)


def bump(saved, out, k, at, size):
    import h5py
    shutil.copy(saved, out + ".part"); ix = index([out + ".part"])
    with h5py.File(out + ".part", "r+") as f:
        key = next(x for x in ix if x[0] == "ml_bssn::trk" and x[2] == 0 and x[3] == k); D = f[ix[key][1]]; m = half(cube(D)[0]); i, j, l = (m + int(q) for q in at); D[l, j, i] += size
    os.replace(out + ".part", out)


def common(loaded, folder, out):
    import h5py
    ix, old = outputs(folder), index([loaded]); it = min(k[1] for k in ix); L = levels(ix); boxes = []; oit = next(iter(old))[1]; change = []
    for k in range(L):
        got = theirs(ix, it, k)
        if got is None: raise SystemExit(f"{folder}: box {k} has no complete state at iteration {it}")
        now, h = got; was, _ = theirs(old, oit, k, 0); change.append(max((abs(now[n] - was[n]).max() for n in THEIRS)))
        before = theirs(old, oit, k, 1)[0]; boxes.append({"h": h, "dt": 0.25 * h, "fields": now, "earlier": before})
    with h5py.File(ix[("ml_bssn::phi", it, 0, 0)][0]) as f: time = float(f[ix[("ml_bssn::phi", it, 0, 0)][1]].attrs["time"])
    write_common(out, time, boxes); print(f"{out}: {L} boxes, half-widths", *[half(b["fields"]["trK"]) for b in boxes]); print("largest change that loading made in any field, box 0 first:", *[f"{c:.2g}" for c in change])


def tobin(p, out):
    time, boxes = read_common(p); b = []
    for k, x in enumerate(boxes):
        fit = lambda d: packed({n: crop(v, half(v) - MORE(k)) for n, v in d.items()}) if d else None
        b.append({"h": x["h"], "dt": x["dt"], "values": fit(x["fields"]), "earlier": fit(x["earlier"])})
    write_bin(out, {"time": time, "step": 0, "boxes": b}); print(f"{out}: {len(b)} boxes,", *[x["values"].shape[0] for x in b], "points a side")


def fields(p, out, courant=0.25):
    import h5py
    with h5py.File(p) as f:
        b = []
        for g in sorted((f[k] for k in f if k.startswith("level")), key=lambda g: -float(g.attrs["spacing"])):
            get = lambda n: g[n][()].transpose(2, 1, 0); vec = lambda n, i: g[n][..., i].transpose(2, 1, 0)
            d = {"chi": get("chi"), "trK": get("K"), "alpha": get("alpha"), **{"g" + c: get("gt_" + c) for c in SYM}, **{"A" + c: get("At_" + c) for c in SYM}, **{"G" + a: vec("Gamma", i) for i, a in enumerate(AX)}, **{"b" + a: vec("beta", i) for i, a in enumerate(AX)}}
            h = float(g.attrs["spacing"]); b.append({"h": h, "dt": courant * h, "values": packed(d), "earlier": None})
        write_bin(out, {"time": float(f.attrs["time"]), "step": 0, "boxes": b})


def same(a, b):
    a, b = read_bin(a), read_bin(b); ok = len(a["boxes"]) == len(b["boxes"])
    for k, (x, y) in enumerate(zip(a["boxes"], b["boxes"])):
        n = int((x["values"] != y["values"]).sum()); ok &= n == 0
        if n: print(f"box {k}: {n} numbers differ, by at most {abs(x['values'] - y['values']).max():.3g}")
    print("every number is the same" if ok else "NOT THE SAME"); return ok


def sameout(a, b):
    import h5py
    x, y = outputs(a), outputs(b); ok = bool(x) and set(x) == set(y); n = 0
    for k in x if ok else []:
        with h5py.File(x[k][0]) as f, h5py.File(y[k][0]) as g: u, v = f[x[k][1]][()], g[y[k][1]][()]
        if not np.array_equal(u, v, equal_nan=True): ok = False; n += 1
    print(f"{len(x)} arrays of the Toolkit: " + ("every number is the same" if ok else f"NOT THE SAME ({n} arrays differ)")); return ok


def par(src, out, changes):
    s = open(src).read()
    for c in changes:
        k, v = c.split("=", 1); s, n = re.subn(rf"(?m)^{re.escape(k)}\s*=.*\n?", lambda m: f"{k} = {v}\n" if v else "", s)
        if not n and v: s = s.rstrip("\n") + f"\n{k} = {v}\n"
    open(out, "w").write(s)


if __name__ == "__main__":
    c, *a = sys.argv[1:] or ["help"]
    if c == "par": par(a[0], a[1], a[2:])
    elif c == "seed": seed(*a)
    elif c == "transplant": transplant(*a)
    elif c == "bump": bump(a[0], a[1], int(a[2]), a[3:6], float(a[6]))
    elif c == "common": common(*a)
    elif c == "tobin": tobin(*a)
    elif c == "fields": fields(*a)
    elif c == "same": sys.exit(not same(*a))
    elif c == "sameout": sys.exit(not sameout(*a))
    else: sys.exit(__doc__)
