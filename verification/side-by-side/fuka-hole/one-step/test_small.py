"""Tests of states.py, judge.py and run_one_step.sh with three small made-up boxes, without the Toolkit:  python test_small.py FOLDER [ONE_STEP_PROGRAM]
With the program, its steps and rates are judged too; in the place of the Toolkit and of the third calculation stand its own numbers, changed on purpose."""
import os, subprocess, struct, sys, zlib
import h5py, numpy as np
import judge, states as S
from states import AX, NF, SYM, THEIRS

W = sys.argv[1]; PROG = sys.argv[2] if len(sys.argv) > 2 else None; M, L, H = 24, 3, 0.8; rng = np.random.default_rng(3)
os.makedirs(W, exist_ok=True); checks = []


def check(name, ok): checks.append(ok); print(("ok      " if ok else "FAILED  ") + name)


def smooth(m, h, t):
    """a smooth state on a box of half-width m"""
    x = h * np.arange(-m, m + 1); X, Y, Z = np.meshgrid(x, x, x, indexing="ij"); d = {}
    for i, n in enumerate(THEIRS): d[n] = 0.02 * np.sin(0.21 * X + 0.13 * i + 0.1 * t) * np.cos(0.17 * Y - 0.3 * i) * np.sin(0.19 * Z + 0.5 * i + 0.4)
    for c in ("xx", "yy", "zz"): d["g" + c] += 1
    d["alpha"] += 0.9; d["chi"] = np.exp(-4 * d["phi"]); return d


def toolkit_file(p, sets, it, prefix="ML_BSSN", suffix="", mode="a"):
    """sets: {(box, time level): (h, fields by the Toolkit's names)}; arrays as the Toolkit's writer leaves them, with one line of padding"""
    with h5py.File(p, mode) as f:
        f.require_group("Parameters and Global Attributes")
        for (k, tl), (h, d) in sets.items():
            for n, v in d.items():
                m = S.half(v); D = f.create_dataset(f"{prefix}::{n}{suffix} it={it} tl={tl} rl={k}", data=np.pad(v.transpose(2, 1, 0), ((0, 0), (0, 0), (0, 1)))); D.attrs["origin"] = [-m * h] * 3; D.attrs["delta"] = [h] * 3; D.attrs["time"] = 0.0


def saved_state(p, boxes, older):
    def sec(n, kind, b): return struct.pack("<H", len(n)) + n.encode() + struct.pack("<IBQ", 1, kind, len(b)) + b + struct.pack("<I", zlib.crc32(b))
    lay = struct.pack("<Q", L) + b"".join(struct.pack("<QQdddQ", 1, 2 * M + 1, 0, 0, 0, 0) for _ in range(L)); head = b"a = 1\n"
    b = b"ROEMERCK" + struct.pack("<IQ", 1, len(head)) + head + sec("tree.layout", 1, lay) + sec("tree.fields", 0, b"".join(S.packed(x).tobytes() for x in boxes)) + sec("tree.older", 0, b"".join(S.packed(x).tobytes() for x in older)) + sec("tree.older.present", 1, bytes([0] + [1] * (L - 1))) + sec("tree.time", 0, struct.pack("<d", 138.24)) + b"END."
    open(p, "wb").write(b + struct.pack("<I", zlib.crc32(b)))


hs = [H / 2 ** k for k in range(L)]; wide = [M + S.MORE(k) for k in range(L)]; st = f"{W}/S0"
for d in ("t/rates", "t/steps_a", "r", "c"): os.makedirs(f"{st}/{d}", exist_ok=True)
for q in (f"{W}/template.h5", f"{st}/loaded.h5", f"{st}/common.h5"):
    if os.path.exists(q): os.remove(q)
# ---- converter: Roemer's saved state -> the Toolkit's -> the common state -> the Rust program's
full = [smooth(m, h, 0) for m, h in zip(wide, hs)]; old = [smooth(m, h, -1) for m, h in zip(wide, hs)]
blank = {(k, tl): (hs[k], {THEIRS[n]: 0 * full[k][n] + 7 for n in THEIRS}) for k in range(L) for tl in range(3)}; toolkit_file(f"{W}/template.h5", blank, 0, mode="w")
toolkit_file(f"{W}/template.h5", {(k, tl): (hs[k], {n: 0 * v for n, v in S.physical(full[k]).items()}) for k in range(L) for tl in range(3)}, 0, "ADMBase")
ours = [{n: S.crop(v, M) for n, v in d.items()} for d in full]; before = [{n: S.crop(v, M) for n, v in d.items()} for d in old]
saved_state(f"{W}/r.ckpt", ours, before[:-1]); S.seed(f"{W}/template.h5", f"{W}/r.ckpt", f"{st}/loaded.h5")
ix = S.index([f"{st}/loaded.h5"]); g, _ = S.theirs(ix, 0, 2); e = max(abs(g[n] - full[2][n]).max() for n in THEIRS); print(f"        points filled from the parent: largest error {e:.1e}, spacing {hs[1]}"); check("the finest box is filled smoothly", e < 1e-6)
check("the points that Roemer has are its own", all(np.array_equal(S.crop(S.theirs(ix, 0, k)[0][n], M), ours[k][n]) for k in range(L) for n in THEIRS if n != "phi"))
check("the earlier values are at time level 1", all(np.array_equal(S.crop(S.theirs(ix, 0, k, 1)[0]["trK"], M), before[k]["trK"]) for k in range(L - 1)))
with h5py.File(f"{st}/loaded.h5") as f: a = S.cube(f["ADMBase::kxy it=0 tl=0 rl=1"])[0]
d = S.theirs(ix, 0, 1)[0]; check("ADMBase's curvature", abs(a - np.exp(4 * d["phi"]) * (d["Axy"] + d["gxy"] * d["trK"] / 3)).max() < 1e-15)
for p in os.listdir(f"{st}/t/rates"): os.remove(f"{st}/t/rates/{p}")
held = [S.theirs(ix, 0, k)[0] for k in range(L)]; out = lambda ds: {(k, 0): (hs[k], {THEIRS[n]: d[n] for n in THEIRS}) for k, d in enumerate(ds)}
toolkit_file(f"{st}/t/rates/all.h5", out(held), 0, mode="w"); S.common(f"{st}/loaded.h5", f"{st}/t/rates", f"{st}/common.h5"); S.tobin(f"{st}/common.h5", f"{st}/r/state.bin")
b = S.read_bin(f"{st}/r/state.bin"); err = max(abs(S.named(b["boxes"][k]["values"])[n] - ours[k][n]).max() for k in range(L) for n in THEIRS); check("round trip to the Rust program", err < 1e-15 and b["boxes"][2]["earlier"] is not None and [x["values"].shape[0] for x in b["boxes"]] == [2 * M + 1] * 3)
t, c = S.read_common(f"{st}/common.h5"); check("the interface's file", set(c[0]["fields"]) == set(S.NAMES) and set(c[0]["earlier"]) == set(S.NAMES))
S.bump(f"{st}/loaded.h5", f"{W}/bumped.h5", 1, (13, -2, 3), 1e-8); x = S.theirs(S.index([f"{W}/bumped.h5"]), 0, 1)[0]["trK"] - held[1]["trK"]; check("bump", np.argwhere(x).tolist() == [[wide[1] + 13, wide[1] - 2, wide[1] + 3]])
if not PROG: print("without the program: the rest is left out"); sys.exit(not all(checks))

# ---- the program, and everything after it
run = f"{W}/r.toml"; open(run, "w").write('format = 4\ndefaults = "0.16"\nsystem = "vacuum"\n[grid]\nspacing = 0.8\npoints = 49\nlevels = 3\n[initial_data]\nkind = "punctures"\n[[initial_data.puncture]]\nbare_mass = 1.0\nposition = [0.0, 0.0, 0.0]\n[gauge]\neta = 1.0\n[evolution]\nt_end = 0.2\ncourant = 0.25\nformulation = "bssn"\n[device]\nkind = "cpu"\n')
prog = lambda *a: subprocess.run([PROG, *a], check=True)
for m in ("rates", "own1", "own2"): prog(m, f"{st}/r/state.bin", f"{st}/r/{m}.bin", run)
prog("coarse", f"{st}/r/state.bin", f"{st}/r/coarse1.bin", run); prog("rates", f"{st}/r/state.bin", f"{st}/r/rates_nodiss.bin", run, "eps=0")
get = lambda n, r=False: [S.named(x["values"], r) for x in S.read_bin(f"{st}/r/{n}.bin")["boxes"]]
R, N = get("rates", True), get("rates_nodiss", True); diss = [{n: R[k][n] - N[k][n] for n in R[k]} for k in range(L)]
def phis(r, k): return {**{n: v for n, v in r.items() if n != "chi"}, "phi": -r["chi"] / (4 * ours[k]["chi"])}
def pad(v, k): return np.pad(v, S.MORE(k), constant_values=np.nan)
def c_rates(var, conv):
    with h5py.File(f"{st}/c/rates_{var}.h5", "w") as f:
        for k in range(L):
            d, w = conv(diss[k], k), conv(R[k], k)
            for n in d:
                f[f"dissipation/box{k}/{n}"] = pad(d[n], k); f[f"all/box{k}/{n}"] = pad(w[n], k); f[f"gauge/box{k}/{n}"] = pad(w[n] - d[n], k)
c_rates("chi", lambda r, k: r); c_rates("phi", phis)
def fake_rates(folder, factor=1.0, state=None):
    os.makedirs(folder, exist_ok=True); [os.remove(f"{folder}/{p}") for p in os.listdir(folder)]; toolkit_file(f"{folder}/state.h5", out(state or held), 0)
    toolkit_file(f"{folder}/rhs.h5", {(k, 0): (hs[k], {THEIRS[n]: pad(phis(R[k], k)[n] + factor * phis(diss[k], k)[n] - phis(diss[k], k)[n], k) for n in THEIRS}) for k in range(L)}, 0, suffix="rhs")
def fake_steps(folder, change=0.0, region="filled"):
    """Roemer's own steps, minus what the two ways of joining differ by (`gap`), with `change` of that added in one region"""
    os.makedirs(folder, exist_ok=True); [os.remove(f"{folder}/{p}") for p in os.listdir(folder)]; sets = {}
    for what, its in (("own1", [4, 2, 1]), ("own2", [8, 4, 2]), ("coarse1", [4] * 3)):
        for k, it in enumerate(its):
            if it > 4 or (what == "own2" and k == 0): continue
            v = get(what)[k]; D = {}
            for n in THEIRS: e = np.zeros_like(v[n]); q = B.reg[k].get(region); e[q] = change * gap[k][n][q] if q is not None else 0; D[THEIRS[n]] = pad(v[n] - gap[k][n] - e, k)
            sets.setdefault(it, {})[(k, 0)] = (hs[k], D)
    # (the same box after the same number of steps is the same output: the later of the two is the one kept)
    for it, s in sets.items(): toolkit_file(f"{folder}/s{it}.h5", s, it)
B = judge.Boxes(S.read_common(f"{st}/common.h5", False)[1]); print("        regions of the middle box:", {n: int(q.sum()) for n, q in B.reg[1].items()})
gap = [{n: 1e-6 * rng.standard_normal(ours[k][n].shape) for n in THEIRS} for k in range(L)]
for what in ("own1", "own2", "coarse1"):
    for way, sign in (("a", 1), ("b", 0)):
        with h5py.File(f"{st}/c/{what}_{way}.h5", "w") as f:
            for k, v in enumerate(get(what)):
                if what == "own2" and k == 0: continue
                for n in THEIRS: f[f"box{k}/{n}"] = pad(v[n] - (0 if sign else gap[k][n]), k)
                f[f"box{k}/chi"] = pad(v["chi"] - (0 if sign else 4 * 0 * v["chi"]), k)
def toolkit_chi():
    """the Toolkit's chi comes from its phi; give the third calculation's way b the same"""
    for what in ("own1", "own2", "coarse1"):
        with h5py.File(f"{st}/c/{what}_b.h5", "r+") as f:
            for g in f.values(): g["chi"][...] = np.exp(-4 * g["phi"][()])
toolkit_chi()
import json
def verdict(case=None): judge.ab(st, case); return json.load(open(f"{st}/verdicts/{'case_' + case if case else 'ab'}.json"))
fake_rates(f"{st}/t/rates"); fake_steps(f"{st}/t/steps_a"); v = verdict(); check("the same in everything, where only the known difference was put in", v == [])
fake_rates(f"{st}/t/rates", 1.01); v = verdict(); check("a changed dissipation is found and named", v != [] and all(f["part"] == "a" and f["who"] == "Toolkit" and f["term"] == "dissipation" for f in v)); fake_rates(f"{st}/t/rates")
fake_steps(f"{st}/t/steps_a", 0.5); v = verdict(); check("a changed join is found, in the filled points only", v != [] and all(f["part"] == "b" and f["region"] == "filled" for f in v)); fake_steps(f"{st}/t/steps_a", 0.18); v = verdict(); check("between the two limits: not decided", v != [] and all(f["word"] == "not decided" for f in v)); fake_steps(f"{st}/t/steps_a")
# ---- the control
s2 = [dict(d) for d in held]; s2[1]["trK"] = s2[1]["trK"].copy(); s2[1]["trK"][wide[1] + 13, wide[1] - 2, wide[1] + 3] += 1e-8
for c, fac, chg, state in (("A", 1, 0, None), ("B", 1.01, 0, None), ("C", 1, 0, s2), ("D", 1, 0.5, None)): fake_rates(f"{st}/cases/{c}/rates", fac, state); fake_steps(f"{st}/cases/{c}/steps_a", chg); verdict(c)
judge.control(st, list("ABCD")); open(f"{W}/key", "w").write("A none\nB epsdiss\nC kpoint 1 13 -2 3\nD order\n"); check("the control passes", judge.reveal(st, f"{W}/key") is True)
open(f"{W}/key", "w").write("A none\nB order\nC kpoint 1 13 -2 3\nD epsdiss\n"); check("a wrong key fails it", judge.reveal(st, f"{W}/key") is False)
# ---- (c)
prog("long", f"{st}/r/state.bin", f"{st}/r/long", run, "2"); prog("long", f"{st}/r/state.bin", f"{st}/r/long", run, "5"); prog("long", f"{st}/r/state.bin", f"{W}/long2", run, "5"); check("going on from a kept state gives the same bits", S.same(f"{st}/r/long/state.bin", f"{W}/long2/state.bin"))
prog("coarse", f"{st}/r/state.bin", f"{W}/one.bin", run); os.makedirs(f"{st}/t/long", exist_ok=True); [os.remove(f"{st}/t/long/{p}") for p in os.listdir(f"{st}/t/long")]
for j in range(6):
    h = S.read_bin(f"{st}/r/long/H_{j:04d}.bin")["boxes"]; toolkit_file(f"{st}/t/long/H.h5", {(k, 0): (hs[k], {"H": pad(h[k]["values"][..., 0] * (2 if j > 2 and k == 0 else 1), k)}) for k in range(L)}, 4 * j, "ML_ADMConstraints")
judge.long(st); txt = open(f"{st}/verdicts/long.txt").read(); check("(c): parted at step 3, in the coarsest box's shells only", "THEY PART first at step 3" in txt and "r = 2.4 to 4: they do not part" in txt)
print("missing, by judge.py:", judge.missing); print(f"{sum(checks)} of {len(checks)} passed"); sys.exit(not all(checks))
