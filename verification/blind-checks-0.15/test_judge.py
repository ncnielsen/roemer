#!/usr/bin/env python3
"""Tests judge.py with invented data, each number just inside or just outside its limit. Nothing is read from the blind runs.   python3 test_judge.py

The times are those the solver writes (output k at k*steps*dt, dt = 0.25/(50 rho), so 1000.0000000000001 at rho = 3 and 6)."""
import contextlib, io, os, shutil, sys, tempfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import judge as J  # noqa: E402

IN, OUT = 1 - 1e-4, 1 + 1e-4  # just inside, just outside an upper limit
ROOT = tempfile.mkdtemp()
COUNT = FAULTS = 0


def times(rho, t_end, every=1):
    dt = 0.25 / (50 * rho)
    return [k * round(every / dt) * dt for k in range(round(t_end / every) + 1)]


def write(path, lines):
    path = os.path.join(ROOT, path)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as f:
        f.writelines(x + "\n" for x in lines)


def verdicts(check, *args):
    """[(check's title, {(mark, what): verdict}, result)] of what the judge prints"""
    out = io.StringIO()
    J.TALLY.clear()
    seen = []
    line, end = J.Check.line, J.Check.end

    def spy_line(self, mark, what, value, limit, verdict):
        lines = self.__dict__.setdefault("seen", {})
        lines[mark, what + (" (again)" if (mark, what) in lines else "")] = verdict
        line(self, mark, what, value, limit, verdict)

    def spy_end(self, passed):
        seen.append((self.__dict__.get("seen", {}), end(self, passed)))
    J.Check.line, J.Check.end = spy_line, spy_end
    try:
        with contextlib.redirect_stdout(out):
            check(ROOT, *args)
    finally:
        J.Check.line, J.Check.end = line, end
    return seen


def expect(name, got, wrong, result):
    """`wrong`: {part of a line's text: verdict} for every counted line that is not PASS; `result`: how the result begins"""
    global COUNT, FAULTS
    COUNT += 1
    lines, end = got
    bad = {f"{m} {w}": v for (m, w), v in lines.items() if v != "PASS" and not v.startswith("(")}
    left = dict(bad)
    ok = end.startswith(result)
    for part, verdict in wrong.items():
        hits = [k for k in left if part in k and left[k] == verdict]
        ok &= len(hits) == 1
        for k in hits:
            del left[k]
    if not ok or left:
        FAULTS += 1
        print(f"WRONG: {name}\n   expected {wrong}, {result}\n   got      {bad}, {end}")


# ---- A
def gowdy(f, late, whole, cut=(), crash=(), missing=(), nan=()):
    shutil.rmtree(os.path.join(ROOT, "collapsing"), ignore_errors=True)
    for r in J.RHOS:
        if r in missing:
            continue
        t = times(r, 1000)
        rows = [f"{x!r},{whole[r] if k == 500 else float('nan') if r in nan and k == 960 else late[r] if k == 950 else 0.0!r}" for k, x in enumerate(t)]
        if r in cut:
            rows.pop()
        if r in crash:
            rows = rows[:900] + ["# crash: non-finite at T = 900"]
        write(f"collapsing/gowdy-collapsing_{r}_{f}_0.05_1_0.25_1000_specified.csv", ["T,linf_g"] + rows)


def good(f):
    """the predicted errors: order 3.98 from rho = 4"""
    return [{r: J.SEEN[f][p][1] * (4 / r) ** 3.98 for r in J.RHOS} for p in ("late", "whole")]


def test_a():
    assert times(3, 1000)[-1] == times(6, 1000)[-1] == 1000.0000000000001 and times(3, 1000)[7] == 7.000000000000001 and times(8, 1000)[-1] == 1000.0
    for i, f in enumerate(("z4c", "ccz4")):
        def case(name, wrong, result="FAILED", late={}, whole={}, **k):
            a, b = good(f)
            gowdy(f, {**a, **late}, {**b, **whole}, **k)
            expect(f"A {f}: {name}", verdicts(J.collapsing)[i], wrong, result)
        case("as predicted", {}, "PASSED")
        for r in J.RHOS:
            case(f"rho {r} ends one output early", {f"A1 rho {r}": "MISSED"}, cut=(r,))
            lost(f, i, f"rho {r} crashes", r, True, crash=(r,))
            lost(f, i, f"rho {r} has a value that is no number", r, False, nan=(r,))
        for r in J.RHOS:
            gowdy(f, *good(f), missing=(r,))
            lines, end = verdicts(J.collapsing)[i]
            note(f"A {f}: rho {r} missing", end.startswith("NOT JUDGED") and all((f"rho {r}" in w or f"to {r}" in w) == (v == "NOT RUN") for (m, w), v in lines.items()))
        for p in ("late", "whole"):
            lim = {r: J.size_limit(J.SEEN[f][p], r) for r in J.RHOS}
            g = good(f)[p == "whole"]
            for r in J.RHOS:
                # the neighbours are chosen so that both orders stay inside their band
                near = {3: lambda e: {3: e, 6: e / 2 ** 4, 8: e / 2 ** 4 * 0.75 ** 4}, 6: lambda e: {3: min(e * 2 ** 3.9, lim[3] * IN), 6: e, 8: e * 0.75 ** 4},
                        8: lambda e: {3: g[3], 6: min(e * (4 / 3) ** 3.6, lim[6] * IN), 8: e}}[r]
                # the limits at rho = 6 and 8 lie on a line of order 3.5, so a size too large at 8 is also an order too low, or a size too large at 6
                order8 = {f"order of the {p} maximum, rho 6 to 8": "MISSED"} if r == 8 else {}
                case(f"{p}, size at rho {r} just inside", {}, "PASSED", **{p: near(lim[r] * IN * IN)})
                case(f"{p}, size at rho {r} just outside", {f"A3 rho {r}: error of g_xx, {p}": "MISSED", **order8}, **{p: near(lim[r] * OUT)})
            for (a, b) in ((3, 6), (6, 8)):
                for o, ok in ((3.5 * OUT, 1), (3.5 * IN, 0), (4.5 * IN, 1), (4.5 * OUT, 0)):
                    s = 0.7 if o < 4 else 1
                    e = {3: g[3] * s, 6: g[3] * s / 2 ** o, 8: g[3] * s / 2 ** o * 0.75 ** 4} if a == 3 else {3: g[6] * s * 2 ** 4, 6: g[6] * s, 8: g[6] * s * 0.75 ** o}
                    case(f"{p}, order {o:.4f} from rho {a} to {b}", {} if ok else {f"order of the {p} maximum, rho {a} to {b}": "MISSED"}, "PASSED" if ok else "FAILED", **{p: e})
            if f == "ccz4":
                # A3 is stricter than A4 at rho = 3, so A4 just inside still misses A3
                two = 2 * J.between(J.PAPER[p], 3)
                assert two > lim[3]
                for m, ok in ((IN, 1), (OUT, 0)):
                    e = {3: two * m, 6: two * m / 2 ** 4.4, 8: two * m / 2 ** 4.4 * 0.75 ** 4}
                    e = {**e, 6: min(e[6], lim[6] * IN)}
                    e[8] = e[6] * 0.75 ** 4
                    gowdy(f, *[{**g0, **(e if q == p else {})} for g0, q in zip(good(f), ("late", "whole"))])
                    lines, end = verdicts(J.collapsing)[i]
                    a4 = [v for (mark, w), v in lines.items() if mark == "A4"][p == "whole"]
                    note(f"A ccz4: {p}, twice the paper's, {'inside' if ok else 'outside'}", (a4 == "PASS") == bool(ok) and end.startswith("FAILED"))


def note(name, ok):
    global COUNT, FAULTS
    COUNT += 1
    if not ok:
        FAULTS += 1
        print(f"WRONG: {name}")


def lost(f, i, name, r, ends, **k):
    """every line that uses the lost run must be missed, no other"""
    gowdy(f, *good(f), **k)
    lines, end = verdicts(J.collapsing)[i]
    must = {(m, w) for (m, w) in lines if (ends if m == "A1" else True) and (f"rho {r}" in w or f"to {r}" in w)}
    note(f"A {f}: {name}", end.startswith("FAILED") and {q for q, v in lines.items() if v == "MISSED"} == must)


# ---- B
def wave(kind, a, d4, d8, gap=0.0, drift=0.0, cut=None, missing=None, nan=None, side=1):
    t, *points = J.WAVES[a]
    w = float(a) / 2
    for n in points:
        f = f"ref_{a}_{n}"
        rows = [f"{T} 0.5 1.5 0.6 1.4 {0.9 + (gap * w if n == points[0] and T == 100 else 0)!r} 1.1 {1 + (drift if T == 200 and n == points[1] else 0)!r} 0" for T in range(0, t + 1, 2)]
        put(f, f"waves/{f}_{t}_2_{kind}.csv", ["# T min50 ..."] + rows, cut, missing, nan, "0.9 1.1", "nan 1.1")
    for r, d in ((4, d4), (8, d8)):
        rows = [f"{x!r},{0.9 - (d * w if side < 0 and k == 60 else 0)!r},{1.1 + (d * w if side > 0 and k == 60 else 0)!r}" for k, x in enumerate(times(r, t, 2))]
        put(r, f"waves/{'shifted-' if kind == 'shifted' else ''}gauge-wave-{a}_{r}_z4c_0.02_0_0.25_{t}_puncture-ch_every=2.csv", ["T,alpha_min,alpha_max"] + rows, cut, missing, nan, ",0.9", ",nan")


def put(key, path, lines, cut, missing, nan, old, new):
    if key == missing:
        if os.path.exists(os.path.join(ROOT, path)):
            os.remove(os.path.join(ROOT, path))
        return
    if key == cut:
        lines = lines[:-1]
    if key == nan:
        assert old in lines[80]
        lines = lines[:80] + [lines[80].replace(old, new)] + lines[81:]
    write(path, lines)


def test_b():
    for r, t in ((4, 666), (8, 666), (4, 374), (8, 374)):
        assert times(r, t, 2)[-1] == t
    for i, kind in enumerate(("plain", "shifted")):
        for a in J.WAVES:
            t, *points = J.WAVES[a]

            def case(name, wrong, result="FAILED", d8=0.01, order=4.0, **k):
                for kk in ("plain", "shifted"):
                    for b in J.WAVES:
                        wave(kk, b, 0.16, 0.01)
                wave(kind, a, d8 * 2 ** order, d8, **k)
                got = verdicts(J.waves)
                expect(f"B {kind} {a}: {name}", got[i], {f"{m} A = {a}: {w}": v for (m, w), v in wrong.items()}, result)
                expect(f"B, the other wave: {kind} {a}: {name}", got[1 - i], {}, "PASSED")
            size, orders = ("B2", "difference of the lapse at rho 8"), ("B3", "order")
            refs = {("B1", "reference, N against"): "MISSED", ("B1", "reference, change"): "MISSED"}
            case("as predicted", {}, "PASSED")
            for side in (1, -1):
                case(f"size just inside, side {side}", {}, "PASSED", d8=0.02 * IN, side=side)
                case(f"size just outside, side {side}", {size: "MISSED"}, d8=0.02 * OUT, side=side)
            for o, ok in ((3.5 * OUT, 1), (3.5 * IN, 0), (4.5 * IN, 1), (4.5 * OUT, 0)):
                case(f"order {o:.4f}", {} if ok else {orders: "MISSED"}, "PASSED" if ok else "FAILED", order=o)
            case("reference just inside", {}, "PASSED", gap=1e-3 * IN, drift=1e-6 * IN)
            case("reference, gap just outside", {("B1", "reference, N against"): "MISSED"}, gap=1e-3 * OUT)
            case("reference, integral just outside", {("B1", "reference, change"): "MISSED"}, drift=1e-6 * OUT)
            for r in (4, 8):
                lost = {orders: "MISSED", **({size: "MISSED"} if r == 8 else {})}
                case(f"rho {r} ends one output early", lost, cut=r)
                case(f"rho {r} has a value that is no number", lost, nan=r)
                case(f"rho {r} missing", {k: "NOT RUN" for k in lost}, "NOT JUDGED", missing=r)
            for n in points:
                f = f"ref_{a}_{n}"
                case(f"{f} ends one output early", {**refs, size: "MISSED", orders: "MISSED"}, cut=f)
                case(f"{f} missing", {k: "NOT RUN" for k in (*refs, size, orders)}, "NOT JUDGED", missing=f)
            case("the coarser reference has a value that is no number", {("B1", "reference, N against"): "MISSED"}, nan=f"ref_{a}_{points[0]}")
            case("the finer reference has a value that is no number", {("B1", "reference, N against"): "MISSED", size: "MISSED", orders: "MISSED"}, nan=f"ref_{a}_{points[1]}")


# ---- C
QUANTITIES = {"macedo": ("centre", "omega", "M", "R99"), "solitonic": ("centre", "omega", "M", "R99"), "compact-boson": ("omega", "M", "Q"), "compact-proca": ("omega", "M", "Q"),
              "sanchis": ("centre", "omega", "M", "Q")}  # what solver/examples/blind_stars.rs prints; mini-II has no R99
HEAD = "star,quantity,printed,ours,units,units_half_step"


def star(s, qs, units={}):
    write(f"stars/{s}.csv", [HEAD] + [f"{s},{q},1,1.000000000,{units.get(q, (0.1, 0.1))[0]:.4f},{units.get(q, (0.1, 0.1))[1]:.4f}" for q in qs] + ["# R99 = 1, solver's central amplitude 1"])


def test_c():
    names = {s: tuple(q for q in QUANTITIES[g] if (s, q) != ("mini-II", "R99")) for g, group in J.STARS.items() for s in group}
    for i, (g, group) in enumerate(J.STARS.items()):
        def judged(name, wrong, result):
            got = verdicts(J.stars)
            expect(f"C {name}", got[i], wrong, result)
            for k, other in enumerate(got):
                if k != i:
                    expect(f"C {name}: another group", other, {}, "PASSED")
        for s, q in names.items():
            star(s, q)
        judged(f"{g}: all inside", {}, "PASSED")
        for s in group:
            for q in names[s]:
                for sign in (1, -1):
                    for u, h, v, result in ((0.4999, 0.4999, "", "PASSED"), (0.5001, 0.5001, "UNDECIDED", "UNDECIDED"), (1.4999, 1.4999, "UNDECIDED", "UNDECIDED"), (1.5001, 1.5001, "MISSED", "FAILED"),
                                            (0.2, 0.4499, "", "PASSED"), (0.2, 0.4501, "MISSED", "FAILED"), (0.2, -0.0501, "MISSED", "FAILED"), (float("nan"), 0, "MISSED", "FAILED")):
                        star(s, names[s], {q: (sign * u, sign * h)})
                        judged(f"{s} {q}: {sign * u}, half step {sign * h}", {f"{s} {q}": v} if v else {}, result)
            write(f"stars/{s}.csv", [HEAD, f"{s},none,0,0,inf,inf"])  # what the program writes if it finds no star
            judged(f"{s}: no star found", {f"{s} none": "MISSED"}, "FAILED")
            write(f"stars/{s}.csv", [HEAD])
            judged(f"{s}: only the heading", {s: "NOT RUN"}, "NOT JUDGED")
            star(s, names[s][:-1])
            judged(f"{s}: a quantity is missing", {s: "NOT RUN"}, "NOT JUDGED")
            os.remove(os.path.join(ROOT, f"stars/{s}.csv"))
            judged(f"{s}: file missing", {s: "NOT RUN"}, "NOT JUDGED")
            star(s, names[s])


try:
    for test in (test_a, test_b, test_c):
        test()
finally:
    shutil.rmtree(ROOT)
print(f"{COUNT} cases, {FAULTS} wrong")
sys.exit(1 if FAULTS else 0)
