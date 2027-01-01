"""The comparison (../ONE_STEP.md, part D): the criteria are those of its section 5.  judge.py COMMAND ...
ab STATE [CASE]                       (a) rates and (b) steps of one state. CASE: a control case, STATE/cases/CASE, whose Toolkit files are judged in the place of STATE/t
long STATE                            (c) H of both programs over the coarse steps
control STATE A B C D                 what each case shows beyond what all show, without reading the key
reveal STATE KEY                      the verdicts of `control` against the key
Each writes its table into STATE/verdicts/. Exit code 3: a file is missing, and what could be judged has been."""
import glob, json, os, re, sys
import numpy as np
from states import NAMES, AX, THEIRS, crop, half, index, levels, named, outputs, read_bin, read_common, theirs, MORE

ROUND, SHARE, TERM, SAME, FOUND, PART = 2e-13, 0.999, 0.9, 0.1, 0.3, 1.5
SHELLS = [(0.9, 1.5), (1.5, 2.4), (2.4, 4), (4, 6), (6, 12), (12, 24), (24, 48), (48, 96), (96, 190)]
missing = []
rms = lambda v: float(np.sqrt(np.mean(v * v))) if v.size else 0.0


class Out:
    def __init__(self, path): os.makedirs(os.path.dirname(path), exist_ok=True); self.f = open(path, "w"); self.path = path
    def __call__(self, *a, show=False):
        print(*a, file=self.f)
        if show: print(*a)


class Boxes:
    """points, distances and regions of every box, at Roemer's points"""
    def __init__(self, st):
        self.b = st; self.L = len(st); self.m = [half(x["fields"]["trK"]) - MORE(k) for k, x in enumerate(st)]
        self.E = self.m[-1] - 3; self.inner = (self.E - 1) // 2; self.reg = []
        for k in range(self.L):
            i = np.arange(-self.m[k], self.m[k] + 1); X = np.meshgrid(i, i, i, indexing="ij"); far = np.maximum.reduce([abs(x) for x in X]); r = self.b[k]["h"] * np.sqrt(sum(x.astype(float) ** 2 for x in X)); ok = r > 1
            lo = self.inner if k < self.L - 1 else -1; E = self.E
            R = {"overwritten": ok & (far <= lo), "inside": ok & (far > lo) & (far <= E - 9)}
            R |= {"outer edge": ok & (far > E - 9)} if k == 0 else {"near the join": ok & (far > E - 9) & (far <= E), "filled": ok & (far > E)}
            self.reg.append({n: q for n, q in R.items() if q.any()}); self.b[k]["far"] = far; self.b[k]["ok"] = ok

    def largest(self, k, n): return float(abs(crop(self.b[k]["fields"][n], self.m[k])[self.b[k]["ok"]]).max(initial=0.0))
    def allowed(self, k, n): return ROUND / self.b[k]["h"] ** 2 * max(1.0, self.largest(k, n))  # at least 1: ONE_STEP.md, section 11


def have(p):
    if os.path.exists(p): return p
    missing.append(p)


def our_boxes(p, rates=False): return [named(b["values"], rates) for b in read_bin(p)["boxes"]] if have(p) else None


class Terms:
    """C's rates: terms of one field of one box"""
    def __init__(self, p):
        import h5py
        self.f = h5py.File(p) if have(p) else None; self.names = [t for t in self.f if t != "all"] if self.f else []
    def __call__(self, t, k, n, m):
        g = self.f.get(f"{t}/box{k}"); return crop(g[n][()], m) if g is not None and n in g else None


def best_term(C, e, k, n, mask, m):
    best = (None, 0.0, 0.0)
    for t in C.names:
        v = C(t, k, n, m)
        if v is None: continue
        v = v[mask]; s = float(v @ v)
        if not np.isfinite(s) or s == 0: continue
        a = float(e @ v) / s; gone = 1 - rms(e - a * v) / rms(e)
        if gone > best[1]: best = (t, gone, a)
    return best


def judge_rates(say, B, C, prog, rates, var, found):
    """(a): a program's rates against C's in the same variable"""
    bad = 0
    for k in range(B.L):
        m, E = B.m[k], B.E
        for n in [x for x in NAMES if x not in ("phi", "chi") or x == var]:
            want = C("all", k, n, m)
            if want is None: missing.append(f"C's rate of {n} in box {k} ({var})"); continue
            e = crop(rates[k][n], m) - want; tol = B.allowed(k, n)
            for reg, mask in B.reg[k].items():
                q = mask & (B.b[k]["far"] <= E) & np.isfinite(want)
                if not q.any(): continue
                v = e[q]; in_ = float(np.mean(abs(v) <= tol)); ok = in_ >= SHARE; line = f"{prog:8} box{k} {n:5} {reg:13} largest {np.nanmax(abs(v)):.2e} rms {rms(v):.2e} allowed {tol:.2e} within {100 * in_:.2f} %"
                if not np.isfinite(v).all(): ok = False; line += f"; {int((~np.isfinite(v)).sum())} values not finite"
                if not ok:
                    t, gone, a = best_term(C, v, k, n, q, m) if np.isfinite(v).all() else (None, 0, 0); term = t if gone >= TERM else None; bad += 1
                    line += f"  DIFFERENCE, term {term or 'not known'}" + (f" ({a:+.3g} of it, {100 * gone:.0f} % removed)" if t else ""); found.append(dict(part="a", who=prog, box=k, field=n, region=reg, term=term))
                say(line)
    say(f"(a) {prog} against the third calculation in {var}: " + ("THE SAME" if not bad else f"A DIFFERENCE FOUND, in {bad} of the combinations of box, field and region"), show=True)


def judge_steps(say, B, what, R, T, Ka, Kb, span, found):
    """(b): D = Roemer - Toolkit against K = C's way a - way b"""
    count = {"the same": 0, "a difference found": 0, "not decided": 0}
    for k in range(B.L):
        if R[k] is None or T[k] is None or k >= len(Ka) or Ka[k] is None: continue
        m = B.m[k]
        for n in [x for x in NAMES if x != "phi"]:
            if n not in Ka[k] or n not in Kb[k]: missing.append(f"C's {n} in box {k} after {what}"); continue
            D = crop(R[k][n], m) - crop(T[k][n], m); K = crop(Ka[k][n], m) - crop(Kb[k][n], m); small = 10 * B.allowed(k, n) * span[k]
            for reg, mask in B.reg[k].items():
                if what == "own1" and reg != "inside": continue
                q = mask & np.isfinite(K)
                if not q.any(): continue
                d = D[q]; x = rms(d); q_ = rms(d - K[q]) / x if x else 0.0; finite = np.isfinite(d).all()
                w = "a difference found" if not finite else "the same" if x <= small or q_ <= SAME else "a difference found" if q_ >= FOUND else "not decided"; count[w] += 1
                say(f"{what:7} box{k} {n:5} {reg:13} D {x:.2e} known K {rms(K[q]):.2e} q {q_:.3f} small below {small:.2e}  {w.upper() if w != 'the same' else w}")
                if w != "the same": found.append(dict(part="b", who=what, box=k, field=n, region=reg, term=None, word=w, q=round(q_, 3) if finite else None))
    n = sum(count.values())
    if not n: return
    w = "A DIFFERENCE FOUND" if count["a difference found"] else "NOT DECIDED" if count["not decided"] else "THE SAME"
    say(f"(b) {what}: {w}: " + ", ".join(f"{c} {w}" for w, c in count.items()), show=True)


def c_boxes(p):
    """C's states by number of box"""
    import h5py
    if not have(p): return None
    with h5py.File(p) as f:
        ks = sorted(int(g[3:]) for g in f if re.fullmatch(r"box\d+", g)); return [{n: f[f"box{k}"][n][()] for n in NAMES if n in f[f"box{k}"]} if k in ks else None for k in range(max(ks) + 1)]


def pieces(say, S, ix0, B):
    """Roemer against the Toolkit directly, where one term can be switched off in both by settings: dissipation, and the damping of the shift"""
    for name, key in (("dissipation", "nodiss"), ("damping of the shift", "nodamp")):
        ix = outputs(f"{S}/t/rates_{key}"); p = f"{S}/r/rates_{key}.bin"
        if not ix or not os.path.exists(p) or not os.path.exists(f"{S}/r/rates.bin"): continue
        full, off = our_boxes(f"{S}/r/rates.bin", True), our_boxes(p, True); it = min(x[1] for x in ix); worst = (0.0, "")
        for k in range(B.L):
            a, b = theirs(ix0, it, k, rates=True), theirs(ix, it, k, rates=True)
            if a is None or b is None: continue
            for n in [x for x in THEIRS if x != "phi"]:
                e = (full[k][n] - off[k][n]) - crop(a[0][n] - b[0][n], B.m[k]); q = B.b[k]["ok"] & (B.b[k]["far"] <= B.E); tol = B.allowed(k, n); x = float(np.mean(abs(e[q]) > 2 * tol)) if q.any() else 0.0
                if x > worst[0]: worst = (x, f"box{k} {n}")
        say(f"beside (a): the {name} by itself, Roemer against the Toolkit, without C: " + ("the same" if worst[0] <= 1 - SHARE else f"DIFFERENT at {100 * worst[0]:.2f} % of the points of {worst[1]}"), show=True)


def ab(S, case=None):
    say = Out(f"{S}/verdicts/{'ab' if case is None else 'case_' + case}.txt"); T = f"{S}/cases/{case}" if case else f"{S}/t"; found = []
    if not have(f"{S}/common.h5"): return
    _, st = read_common(f"{S}/common.h5", earlier=False); B = Boxes(st); L = B.L
    say(f"# {S} {case or ''}: {L} boxes, evolved to i = {B.E}; criteria of ONE_STEP.md, section 5")
    ix0 = outputs(f"{T}/rates"); it0 = min((x[1] for x in ix0), default=None)
    if case and ix0:  # the state from which the case began
        bad = []
        for k in range(L):
            got = theirs(ix0, it0, k)
            if got is None: missing.append(f"{T}/rates: the state of box {k}"); continue
            for n in THEIRS:
                e = abs(crop(got[0][n], B.m[k]) - crop(st[k]["fields"][n], B.m[k])); hit = (e > 1e-15 * max(1, B.largest(k, n))) & B.b[k]["ok"]
                if hit.any():
                    at = np.array(np.unravel_index(np.argmax(np.where(hit, e, 0)), e.shape)) - B.m[k]; reg = next(r for r, q in B.reg[k].items() if (q & hit).any()); bad.append(k); found.append(dict(part="state", who="Toolkit", box=k, field=n, region=reg, term="state", at=at.tolist() if hit.sum() < 9 else None, points=int(hit.sum())))
                    say(f"state: box{k} {n} differs at {int(hit.sum())} points, most at {at.tolist()}, by {e.max():.3g}", show=True)
        if not bad: say("state: the same as the common one", show=True)
    for prog, var in (("Roemer", "chi"), ("Toolkit", "phi")):
        if case and prog == "Roemer": continue
        if prog == "Roemer": rates = our_boxes(f"{S}/r/rates.bin", True)
        else:
            rates = [theirs(ix0, it0, k, rates=True) for k in range(L)] if ix0 else [None]
            if any(x is None for x in rates): missing.append(f"{T}/rates: rates of every box"); rates = None
            else: rates = [x[0] for x in rates]
        C = Terms(f"{S}/c/rates_{var}.h5")
        if rates and C.f: judge_rates(say, B, C, prog, rates, var, found)
    if not case and ix0: pieces(say, S, ix0, B)
    ix = {}
    for d in sorted(glob.glob(f"{T}/steps_*")): ix |= outputs(d)
    for what, own in (("own1", 1), ("own2", 2), ("coarse1", None)):
        R = our_boxes(f"{S}/r/{what}.bin"); last = 2 ** (L - 1); its = [last if own is None else own * 2 ** (L - 1 - k) for k in range(L)]
        t = [theirs(ix, it, k) if it <= last else None for k, it in enumerate(its)]; t = [x[0] if x else None for x in t]
        if all(x is None for x in t):
            if not case: missing.append(f"{T}: the Toolkit's {what}")
            continue
        Ka, Kb = c_boxes(f"{S}/c/{what}_a.h5"), c_boxes(f"{S}/c/{what}_b.h5")
        if R and Ka and Kb: judge_steps(say, B, what, R, t, Ka, Kb, [x["dt"] * own if own else st[0]["dt"] for x in st], found)
    first = [f for f in found if f["part"] != "state"]
    if first:
        say("where: " + "; ".join(sorted({f"{f['who']}: box{f['box']} {f['region']}" + (f", {f['term']}" if f["term"] else "") for f in first})[:12]), show=True)
    json.dump(found, open(f"{S}/verdicts/{'ab' if case is None else 'case_' + case}.json", "w"), indent=0); print("table:", say.path)


def control(S, cases):
    """What a case shows and another does not. What all cases show alike is no work of the control: it belongs to the comparison itself"""
    paths = [f"{S}/verdicts/case_{c}.json" for c in cases]
    if not all([have(p) for p in paths]): return
    F = {c: json.load(open(p)) for c, p in zip(cases, paths)}; key = lambda f: (f["part"], f["who"], f["box"], f["field"], f["region"], f["term"]); shared = set.intersection(*[{key(f) for f in v} for v in F.values()]); out = {}
    for c, v in F.items():
        own = [f for f in v if key(f) not in shared]; points = [f for f in own if f["part"] == "state" and f.get("at")]; terms = {f["term"] for f in own if f["part"] == "a"}; joins = [f for f in own if f["part"] in ("b", "state") and f["region"] in ("filled", "near the join")]
        edge = [f for f in own if f["part"] == "state"]; edge = bool(edge) and all(f["region"] == "filled" for f in edge)  # only filled values of the start differ: section 11
        if points: out[c] = dict(word="state", box=points[0]["box"], field=points[0]["field"], at=points[0]["at"])
        elif edge: out[c] = dict(word="join")
        elif terms and terms - {None}: out[c] = dict(word="term", term=max(terms - {None}, key=lambda t: sum(f["term"] == t for f in own)))
        elif terms: out[c] = dict(word="term", term=None)
        elif any(f["region"] == "filled" for f in joins): out[c] = dict(word="join")
        elif own: out[c] = dict(word="other", first=own[0])
        else: out[c] = dict(word="the same")
        print(f"case {c}: {json.dumps(out[c])}")
    if shared: print(f"in all cases alike, so not put in by the control: {len(shared)} findings; they belong to the comparison itself")
    json.dump(out, open(f"{S}/verdicts/control.json", "w"), indent=0); print("The verdicts stand in verdicts/control.json. Only now may the key be read: reveal.")


def reveal(S, path):
    """KEY: a line for each case: A epsdiss | B order | C none | D kpoint BOX I J K"""
    if not have(f"{S}/verdicts/control.json"): return
    said = json.load(open(f"{S}/verdicts/control.json")); good = True
    for c, w, *at in [q.split("#")[0].split() for q in open(path) if q.split("#")[0].strip()]:
        v = said[c]; ok = {"epsdiss": v["word"] == "term" and "dissipation" in str(v.get("term")), "order": v["word"] == "join", "none": v["word"] == "the same", "kpoint": v["word"] == "state" and v.get("field") == "trK" and [v.get("box")] + list(v.get("at") or []) == [int(x) for x in at]}[w]; good &= ok
        print(f"case {c}: put in: {w} {' '.join(at)}; said: {json.dumps(v)}: " + ("right" if ok else "WRONG"))
    print("CONTROL PASSED" if good else "CONTROL FAILED: nothing is judged"); open(f"{S}/verdicts/control.txt", "w").write("passed\n" if good else "failed\n"); return good


def long(S):
    say = Out(f"{S}/verdicts/long.txt"); import h5py
    if not have(f"{S}/common.h5"): return
    _, st = read_common(f"{S}/common.h5", earlier=False); B = Boxes(st); ix = outputs(f"{S}/t/long"); L = B.L; one = 2 ** (L - 1); rows = []; masks = []
    for k in range(L):
        far = B.b[k]["far"]; r = B.b[k]["h"] * np.sqrt(sum(np.meshgrid(*[np.arange(-B.m[k], B.m[k] + 1.0) ** 2] * 3, indexing="ij"))); q = (far <= B.E - 1) & ((2 * far > B.m[k]) if k < L - 1 else True); masks.append([q & (r > a) & (r <= b) for a, b in SHELLS])
    step = 0
    while os.path.exists(f"{S}/r/long/H_{step:04d}.bin") and ("ml_admconstraints::h", step * one, 0, 0) in ix:
        R = read_bin(f"{S}/r/long/H_{step:04d}.bin"); s = np.zeros((2, len(SHELLS))); n = np.zeros(len(SHELLS))
        for k in range(L):
            p, d = ix[("ml_admconstraints::h", step * one, 0, k)]
            with h5py.File(p) as f: T = crop(cube_(f[d]), B.m[k])
            for j, q in enumerate(masks[k]): n[j] += q.sum(); s[0, j] += (R["boxes"][k]["values"][..., 0][q] ** 2).sum(); s[1, j] += (T[q] ** 2).sum()
        rows.append(np.concatenate([[R["time"]], *np.sqrt(s / np.maximum(n, 1))])); step += 1
    if not rows: missing.append("H of both programs at the same steps"); return
    A = np.array(rows); J = len(SHELLS); say("# t, then ours / Toolkit = ratio of rms H in the shells of r", *[f"{a}-{b}" for a, b in SHELLS])
    with np.errstate(all="ignore"): Q = A[:, 1:1 + J] / A[:, 1 + J:]
    for a, q in zip(A, Q): say(f"{a[0]:.4g}", *[f"{x:.3g}/{y:.3g}={z:.3f}" for x, y, z in zip(a[1:], a[1 + J:], q)])
    print(f"(c) {step - 1} coarse steps in both, t = {A[0, 0]:.4g} to {A[-1, 0]:.4g}"); parted = []
    for j, (a, b) in enumerate(SHELLS):
        if not np.isfinite(Q[:, j]).any(): say(f"r = {a} to {b}: no values", show=True); continue
        x = ~np.isfinite(Q[:, j]) | (Q[:, j] > PART) | (Q[:, j] < 1 / PART); w = next((i for i in range(len(x) - 2) if x[i:i + 3].all()), None)
        if w is not None: parted.append((w, j))
        say(f"r = {a} to {b}: " + ("they do not part" if w is None else f"THEY PART at step {w}, t = {A[w, 0]:.4g}, ratio {Q[w, j]:.2f}") + f"; ratio at the start {Q[0, j]:.3f}, at the end {Q[-1, j]:.3f}", show=True)
    say("(c) " + (f"THEY PART first at step {min(parted)[0]}, in r = {SHELLS[min(parted)[1]][0]} to {SHELLS[min(parted)[1]][1]}" if parted else "NOTHING PARTS in these steps"), show=True); print("table:", say.path)


def cube_(d):
    from states import cube
    return cube(d)[0]


if __name__ == "__main__":
    c, *a = sys.argv[1:] or [""]; good = True
    if c == "ab": ab(*a)
    elif c == "control": control(a[0], a[1:])
    elif c == "reveal": good = reveal(*a)
    elif c == "long": long(*a)
    else: sys.exit(__doc__)
    if missing: print("MISSING, so not judged:", *dict.fromkeys(missing), sep="\n  "); sys.exit(3)
    sys.exit(0 if good else 1)
