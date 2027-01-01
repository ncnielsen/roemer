"""The tests of README.md, with the criteria written there.

python3 tests.py [numbers of tests]
"""
import functools
import os
import sys
import tempfile
import time

import numpy as np

import boxes as bx
import equations as eq
import exact
import fast

RESULTS = []
DX = 0.1                # coarsest spacing of the convergence tests


def report(test, text, good):
    RESULTS.append((test, good))
    print("%-4s test %2d  %s" % ("ok" if good else "FAIL", test, text), flush=True)


def order(coarse, fine):
    return np.log2(coarse / fine)


def test_points(count=12):
    r = np.random.default_rng(20270101)
    p = r.normal(size=(3, count))
    return p * (2.0 + 2.0 * r.random(count)) / np.sqrt((p ** 2).sum(axis=0))


@functools.lru_cache(maxsize=12)
def block(which, t, centre, h, half, variable):
    """The exact fields on a cube of points about `centre`."""
    if variable == "phi":
        out = block(which, t, centre, h, half, "chi").copy()
        out[eq.CONF] = -0.25 * np.log(out[eq.CONF])
        return out
    i = h * np.arange(-half, half + 1)
    out = np.empty((eq.NF,) + (len(i),) * 3)
    flat = out.reshape(eq.NF, -1)
    at = np.unravel_index(np.arange(flat.shape[1]), out.shape[1:])
    for q in range(0, flat.shape[1], 20000):        # a part at a time: memory
        x, y, z = (c + i[s[q:q + 20000]] for c, s in zip(centre, at))
        for n, j in enumerate(exact.solution(which, t, x, y, z, variable,
                                             second=False)):
            flat[n, q:q + 20000] = j.v
    out.flags.writeable = False             # kept for the next call
    return out


def test1():
    for which in ("hole", "gauge wave"):
        for v in ("chi", "phi"):
            J = exact.solution(which, 0.2, *test_points(200), v)
            S = eq.summed(eq.rates(exact.given(J), v))
            bad = max(abs(S[n] - J[n].d[0]).max() for n in range(eq.ALPHA))
            size = max(abs(J[n].d[0]).max() for n in range(eq.ALPHA))
            least = min(abs(J[n].d[0]).max() for n in range(eq.ALPHA))
            # The gauge is not that of the exact solution: its rates directly.
            a = (-2 * J[17].v * J[13].v + sum(J[18 + i].v * J[17].d[i + 1]
                                              for i in range(3)))
            bad = max(bad, abs(S[17] - a).max())
            for i in range(3):
                b = (0.75 * J[14 + i].v - J[18 + i].v
                     + sum(J[18 + j].v * J[18 + i].d[j + 1] for j in range(3)))
                bad = max(bad, abs(S[18 + i] - b).max())
            report(1, "%s, %s: largest difference %.1e (rates: largest %.1e, "
                   "smallest field %.1e)" % (which, v, bad, size, least),
                   bad <= 1e-13)


def test2():
    """A is changed by a trace-free field that solves nothing, K as well."""
    P = test_points(50)
    X = exact.coordinates(0.2, *P)
    J = exact.solution("hole", 0.2, *P, "phi")
    rng = np.random.default_rng(5)
    g = [[J[n] for n in row] for row in eq.METRIC]
    gu = eq.inverse(g, True)
    wave = lambda: 0.1 * eq.total(c * x for c, x in zip(rng.normal(size=4), X)).sin()
    S = eq.sym(lambda i, j: wave())
    tr = eq.total(gu[i][j] * S[i][j] for i in range(3) for j in range(3))
    for i, j in eq.PAIRS:
        n = eq.CURV[i][j]
        J[n] = J[n] + S[i][j] - g[i][j] * tr / 3.0
    J[eq.TRK] = J[eq.TRK] + wave()
    T = eq.rates(exact.given(J), "phi")
    A = [[J[n] for n in row] for row in eq.CURV]
    R = range(3)
    Au = [[eq.total(gu[i][k] * gu[j][l] * A[k][l] for k in R for l in R)
           for j in R] for i in R]
    al, bad, size = J[eq.ALPHA], 0.0, 0.0
    for i in R:
        lhs = -2.0 * eq.total((al * Au[i][j]).diff(j + 1) for j in R).v
        # B09 (14), index up: d_j A^ij + Gamma^i_jk A^jk (det g = 1)
        #                      + 6 A^ij d_j phi - 2/3 g^ij d_j K
        conn = eq.total(0.5 * gu[i][l] * (g[l][j].diff(k + 1) + g[l][k].diff(j + 1)
                        - g[j][k].diff(l + 1)) * Au[j][k]
                        for j in R for k in R for l in R)
        M = (eq.total(Au[i][j].diff(j + 1) + 6.0 * Au[i][j] * J[0].diff(j + 1)
                      - 2.0 / 3.0 * gu[i][j] * J[13].diff(j + 1) for j in R)
             + conn).v
        rhs = T["lapse_gradient"][14 + i] + T["gamma_momentum"][14 + i]
        bad = max(bad, abs(rhs - lhs - 2.0 * al.v * M).max())
        size = max(size, abs(2 * al.v * M).max())
    report(2, "largest difference %.1e, the added multiple itself %.1e"
           % (bad, size), bad <= 1e-12)


def errors_on_grid(which, variable, h, what):
    """Values of all terms (or the constraint) at the test points, on grids of
    spacing h, and the values with exact derivatives."""
    P = test_points()
    got = []
    for c in P.T:
        F = block(which, 0.2, tuple(c), h, 3, variable)
        got.append(fast.evaluate(what, F, 3, 4, h, variable)[:, 0, 0, 0])
    return np.array(got).T


def test3():
    for which in ("hole", "gauge wave"):
        for v in ("chi", "phi"):
            T = eq.rates(exact.given(exact.solution(which, 0.2, *test_points(), v)), v)
            names = fast.term_list(v)
            true = np.array([T[t][n] for t, n in names])
            every = [np.sqrt(((errors_on_grid(which, v, DX / 2 ** m, "terms") - true)
                              ** 2).mean(axis=1)) for m in range(5)]
            for t in eq.TERMS:
                # Two halvings more for the terms with first derivatives only;
                # README.md says why.
                more = which == "hole" and t in ("advection", "dissipation")
                E = every[:5 if more else 3]
                with np.errstate(all="ignore"):
                    o = order(E[-2], E[-1])
                rows = [q for q, (s, _) in enumerate(names) if s == t]
                e = [np.sqrt((x[rows] ** 2).sum()) for x in E]
                floor = 1e-13 if t == "dissipation" else 1e-11
                live = [q for q in rows if E[-1][q] > floor]
                if t == "dissipation":
                    good = all(4.7 <= o[q] <= 5.3 for q in live)
                else:
                    good = all(o[q] >= 3.7 for q in live)
                text = "%s, %s, %s: errors " % (which, v, t)
                text += " ".join("%.1e" % x for x in e)
                if live:
                    text += ", orders %.2f to %.2f" % (min(o[live]), max(o[live]))
                report(3, text, good)


def test4():
    for which in ("hole", "gauge wave"):
        D = []
        for m in range(3):
            c = errors_on_grid(which, "chi", DX / 2 ** m, "rates")
            p = errors_on_grid(which, "phi", DX / 2 ** m, "rates")
            chi = exact.solution(which, 0.2, *test_points(), "chi")[0].v
            p[0] = -4.0 * chi * p[0]
            D.append(np.sqrt(((c - p) ** 2).mean(axis=1)))
        live = D[2] > 1e-11
        if not live.any():
            report(4, "%s: largest difference %.1e %.1e %.1e, all below 1e-11"
                   % (which, *(d.max() for d in D)), True)
            continue
        o = order(D[1][live], D[2][live])
        report(4, "%s: largest difference %.1e %.1e %.1e, orders %.2f to %.2f "
               "in %d fields" % (which, *(d.max() for d in D), o.min(), o.max(),
                                 live.sum()), o.min() >= 3.7)


def test5():
    for which in ("hole", "gauge wave"):
        for v in ("chi", "phi"):
            E = np.array([np.sqrt((errors_on_grid(which, v, DX / 2 ** m,
                                                  "hamiltonian") ** 2).mean(axis=1))
                          for m in range(3)])
            for q, name in enumerate(("evolved", "metric")):
                o = order(E[1, q], E[2, q])
                report(5, "%s, %s, connection %s: %.1e %.1e %.1e, order %.2f"
                       % (which, v, name, *E[:, q], o), o >= 3.7)


def test6():
    for v in ("chi", "phi"):
        for divide in (True, False):
            F = block("hole", 0.2, (2.0, 1.0, 0.5), 0.05, 6, v)
            b = fast.evaluate("rates", F, 3, 10, 0.05, v, divide, use_numba=False)
            T = fast.evaluate("terms", F, 3, 10, 0.05, v, divide)
            s = np.zeros_like(b)
            for (t, n), x in zip(fast.term_list(v), T):
                s[n] += x
            d = [abs(s - b).max()]
            if fast.numba:
                a = fast.evaluate("rates", F, 3, 10, 0.05, v, divide, use_numba=True)
                d.append(abs(a - b).max())
            report(6, "%s, inverse %s: terms against sum %.1e, numba against "
                   "numpy %s" % (v, "divided" if divide else "undivided", d[0],
                                 "%.1e" % d[1] if len(d) > 1 else "not installed"),
                   max(d) <= 1e-13)


CENTRE = (2.5, 1.0, 0.7)
AWAY = (5.0, 2.0, 1.5)      # for boxes whose edges would reach into the hole


def one_box(h, half, opt, steps, dt=None, which="hole", F=None, centre=CENTRE):
    F = block(which, 0.0, centre, h, half, opt.variable) if F is None else F
    valid = F.shape[-1] // 2
    for _ in range(steps):
        F, valid = bx.rk4(F, h, opt.courant * h if dt is None else dt, 0, opt,
                          valid=valid)
    return bx.middle(F, valid)


def nest(opt, h=0.1, own=(20, 12), levels=2, earlier=True, callbacks=(),
         centre=CENTRE):
    """Parent and children about `centre`, from the exact solution at the start
    and with earlier values from a step backwards in the same gauge."""
    out = []
    for k in range(levels):
        s = h / 2 ** k
        full = own[k] + (12 if k == 0 else opt.width)
        big = block("hole", 0.0, centre, s, full + (12 if k == 0 else 0), opt.variable)
        E = None
        if earlier and k < levels - 1:
            back = bx.Options(variable=opt.variable, eps=-opt.eps)
            B = big if k == 0 else block("hole", 0.0, centre, s, full + 12,
                                         opt.variable)
            E, v = bx.rk4(B, s, -opt.courant * s, 0, back)
            E = bx.middle(E, v)
        out.append(bx.Box(bx.middle(big, full).copy(), s, opt.courant * s,
                          own[k], E))
    return bx.Nest(out, opt, *callbacks)


def same(a, b):
    return np.array_equal(a, b, equal_nan=True)


def test7():
    O = bx.Options
    base = one_box(0.1, 16, O(), 1)
    # Trace of A.
    step = one_box(0.1, 16, O(trace="step"), 1)
    other = [n for n in range(eq.NF) if n not in bx.CUR]
    change = base[7:13] - step[7:13]

    def trace(F):
        gu = eq.inverse([[F[n] for n in r] for r in eq.METRIC])
        return eq.total(w * gu[i][j] * F[n] for w, n, (i, j)
                        in zip(bx.DOUBLE, bx.CUR, eq.PAIRS))
    along = abs(change - base[1:7] * trace(base) / 3.0).max()
    report(7, "trace removed after the step: other fields unchanged, A changed by "
           "its trace part (%.1e), trace %.1e before, %.1e after"
           % (along, abs(trace(base)).max(), abs(trace(step)).max()),
           same(base[other], step[other]) and along < 1e-15
           and abs(trace(step)).max() < 1e-15 and not same(base, step))
    stage = one_box(0.1, 16, O(trace="stage"), 1)
    d = abs(stage - step).max()
    report(7, "trace removed after every stage: differs from after the step by "
           "%.1e, less than the trace itself" % d,
           0 < d < abs(trace(base)).max() and abs(trace(stage)).max() < 1e-15)
    # Determinant.
    unit = one_box(0.1, 16, O(unit_det=True), 1)
    other = [n for n in range(eq.NF) if n not in bx.MET]
    det = lambda F: np.linalg.det(np.moveaxis(
        F[np.array(eq.METRIC)], (0, 1), (-2, -1)))
    ratio = unit[1:7] / base[1:7]
    report(7, "determinant: other fields unchanged, metric scaled by one number "
           "a point, |det - 1| %.1e before, %.1e after" % (
               abs(det(base) - 1).max(), abs(det(unit) - 1).max()),
           same(base[other], unit[other]) and np.ptp(ratio, axis=0).max() < 1e-13
           and abs(det(unit) - 1).max() < 1e-14 and not same(base, unit))
    # Inverse metric.
    F = block("hole", 0.0, CENTRE, 0.1, 4, "chi").copy()
    ev = lambda G, **k: fast.evaluate("rates", G, 3, 6, 0.1, "chi", **k)
    d1 = abs(ev(F) - ev(F, divide=False)).max()
    F[1:7] *= 1.01
    u, w = ev(F), ev(F, divide=False)
    changed = [n for n in range(eq.NF) if not same(u[n], w[n])]
    report(7, "inverse: no change when det = 1 (%.1e); otherwise only A, K and G "
           "change (fields %s)" % (d1, changed),
           d1 < 1e-13 and changed == list(range(7, 17)))
    # Strength of dissipation and damping.
    F = block("hole", 0.0, CENTRE, 0.1, 4, "chi")
    w = ev(F, eta=2.0)
    changed = [n for n in range(eq.NF) if not same(ev(F)[n], w[n])]
    d = abs(ev(F)[18:] - w[18:] - F[18:, 3:6, 3:6, 3:6]).max()
    report(7, "damping: only the shift changes, by minus the shift (%.1e)" % d,
           changed == [18, 19, 20] and d < 1e-14)
    T0, T1 = (fast.evaluate("terms", F, 3, 6, 0.1, "chi", eps=e) for e in (.1, .2))
    L = fast.term_list("chi")
    report(7, "dissipation: only its own term changes, in all fields, twofold",
           all((t == "dissipation") != same(a, b)
               and (t != "dissipation" or abs(2 * a - b).max() < 1e-15)
               for (t, n), a, b in zip(L, T0, T1)))
    # Nested boxes.
    for edge in ("stages", "shrink"):
        firsts = []

        def run(**k):
            first = []
            o = O(edge=edge, **k)
            N = nest(o, callbacks=(None, lambda j, b: first.append(b.F.copy())))
            N.advance()
            firsts.append(first)
            return [b.F for b in N.b]
        ref = run()
        p, c = ref
        same_points = same(bx.middle(p, 6), bx.middle(c, 12)[:, ::2, ::2, ::2])
        report(7, "%s: coinciding points of the parent equal the child's" % edge,
               same_points)
        again = run(fill_again=True)
        report(7, "%s: edges filled again: only the child's edge points change" % edge,
               same(again[0], p) and same(bx.middle(again[1], 12), bx.middle(c, 12))
               and not same(again[1], c))
        less = run(leave_out=2)
        uncopied = firsts[-1][0]
        want = uncopied.copy()
        bx.middle(want, 4)[...] = bx.middle(p, 4)
        report(7, "%s: two layers left out of the copying: only these layers of "
               "the parent change" % edge, same(less[1], c) and same(less[0], want)
               and not same(less[0], p))
        run(points=6)
        a, b = firsts[0][1], firsts[-1][1]
        if edge == "shrink":
            good = (same(bx.middle(a, 12), bx.middle(b, 12)) and not same(a, b)
                    and same(firsts[0][0], firsts[-1][0]))
            text = "first step: only edge points change"
        else:
            # Three fills, each felt three points further in.
            good = (same(bx.middle(a, 3), bx.middle(b, 3)) and not same(
                bx.middle(a, 4), bx.middle(b, 4)) and same(firsts[0][0], firsts[-1][0]))
            text = "first step: points |i| <= 3 of 12 unchanged, 4 changed"
        report(7, "%s: interpolation with 6 points: %s" % (edge, text), good)
        both = run(edges_too=True, unit_det=True, trace="stage")
        D = det(both[1])
        part = run(unit_det=True, trace="stage")
        report(7, "%s: constraints also at the edges: |det - 1| there %.1e, "
               "without the option %.1e" % (edge, abs(D - 1).max(),
                                            abs(det(part[1]) - 1).max()),
               abs(D - 1).max() < 1e-14 < abs(det(part[1]) - 1).max())


def order_report(test, text, runs, low, high, each):
    """Runs at three steps of refinement, at the same points."""
    a, b = runs[0] - runs[1], runs[1] - runs[2]
    rms = lambda d: np.sqrt((d ** 2).mean(axis=(1, 2, 3)))
    whole = order(np.sqrt((a ** 2).mean()), np.sqrt((b ** 2).mean()))
    o = order(rms(a), rms(b))
    report(test, "%s: differences %.1e %.1e, order %.2f, by field %.2f to %.2f"
           % (text, np.sqrt((a ** 2).mean()), np.sqrt((b ** 2).mean()), whole,
              o.min(), o.max()), low <= whole <= high and o.min() >= each)


def test8():
    for v in ("chi", "phi"):
        opt = bx.Options(variable=v)
        runs = [bx.middle(one_box(0.1 / 2 ** m, 14 * 2 ** m, opt, 2 ** m),
                          2 * 2 ** m)[:, ::2 ** m, ::2 ** m, ::2 ** m]
                for m in range(3)]
        order_report(8, v + ", spacing and step halved", runs, 3.7, 4.5, 3.5)
        F = block("hole", 0.0, CENTRE, 0.1, 50, v)
        runs = [bx.middle(one_box(0.1, None, opt, 2 ** m, 0.025 / 2 ** m,
                                  F=bx.middle(F, 2 + 12 * 2 ** m)), 2)
                for m in range(3)]
        order_report(8, v + ", step alone halved", runs, 3.7, 4.5, 3.5)


def test9():
    alone = {}
    for v in ("chi", "phi"):
        for m in range(2):
            n = 2 ** m
            big = one_box(0.05 / n, 12 * n + 24 * n, bx.Options(variable=v), 2 * n,
                          centre=AWAY)
            alone[v, m] = bx.middle(big, 12 * n)
    for edge, low in (("shrink", 2.7), ("stages", 1.5)):
        for v in ("chi", "phi"):
            for points in (4, 6):
                E, deep = [], []
                for m in range(2):
                    n = 2 ** m
                    opt = bx.Options(variable=v, edge=edge, points=points)
                    N = nest(opt, 0.1 / n, (18 * n if m else 20, 12 * n),
                             centre=AWAY)
                    # The parent's region shrinks by 12 points a step.
                    N.b[0].F = block("hole", 0.0, AWAY, 0.1 / n,
                                     18 * n + 12 * n, v).copy()
                    N.b[0].valid = N.b[0].F.shape[-1] // 2
                    for _ in range(n):
                        N.advance()
                    d = abs(bx.middle(N.b[1].F, 12 * n) - alone[v, m])
                    E.append(d.max())
                    deep.append(bx.middle(d, 4 * n).max())
                o = order(*E)
                report(9, "%s, %s, %d points: largest difference %.1e %.1e, order "
                       "%.2f; well inside %.1e %.1e, order %.2f" % (
                           edge, v, points, *E, o, *deep, order(*deep)), o >= low)


def test13():
    """The two forms of the second derivatives of the lapse."""
    lapse = "lapse_second_derivatives"
    for v in ("chi", "phi"):
        J = exact.solution("hole", 0.2, *test_points(), v)
        X = exact.coordinates(0.2, *test_points())
        for e in (0.0, 0.01):
            if e:       # det g = 1 + e at every point, slopes changed as well
                s = (1.0 + e * (1.0 + 0.3 * X[1].sin())) ** (1.0 / 3.0)
                J = [s * j if n in bx.MET else j for n, j in enumerate(J)]
            g = [[J[n].v for n in row] for row in eq.METRIC]
            det = np.linalg.det(np.moveaxis(np.array(g), -1, 0))
            for divide in (True, False):
                a, b = (eq.rates(exact.given(J), v, divide, lapse_trace=w)
                        for w in ("contracted", "reduced"))
                gu = eq.inverse(g, divide)
                c = J[0]
                em4 = c.v if v == "chi" else np.exp(-4 * c.v)
                dp = [x / (-4 * c.v) if v == "chi" else x for x in c.d[1:]]
                cross = sum(gu[k][l] * dp[k] * J[17].d[l + 1]
                            for k in range(3) for l in range(3))
                # contracted minus reduced. g^ij g_ij = 3 q, with q = det g for
                # the undivided inverse and 1 for the divided one. The trace
                # gains 6 (q - 1) cross and enters K with a minus sign; the
                # trace-free part gains 2 g_ij (1 - q) cross, also with a minus.
                q = 1.0 if divide else det
                want = {n: 0.0 for n in range(eq.NF)}
                want[13] = -6.0 * em4 * (q - 1.0) * cross
                for i, j in eq.PAIRS:
                    want[eq.CURV[i][j]] = 2.0 * em4 * (q - 1.0) * g[i][j] * cross
                bad = max(abs(a[t][n] - b[t][n] - (want[n] if t == lapse else 0)).max()
                          for t in eq.TERMS for n in a[t])
                size = [abs(a[lapse][n] - b[lapse][n]).max() for n in (13, 7)]
                report(13, "%s, det g - 1 up to %.1e, inverse %s: difference of the "
                       "forms %.1e in K, %.1e in Axx, as derived to %.1e" % (
                           v, abs(det - 1).max(), "divided" if divide else
                           "undivided", *size, bad), bad <= 1e-15
                       and (max(size) <= 1e-15 or (e > 0 and not divide))
                       and (min(size) > 1e-6 or divide or not e))
    F = block("hole", 0.2, (2.0, 1.0, 0.5), 0.05, 6, "chi").copy()
    F[1:7] *= 1.01
    for v in ("chi", "phi"):
        if v == "phi":
            F[0] = -0.25 * np.log(F[0])
        for divide in (True, False):
            ev = lambda what="rates", **k: fast.evaluate(what, F, 3, 10, 0.05, v,
                                                         divide, **k)
            T = ev("terms", lapse_trace="reduced")
            p = ev(use_numba=False, lapse_trace="reduced")
            s = np.zeros_like(p)
            for (t, n), x in zip(fast.term_list(v), T):
                s[n] += x
            d = abs(s - p).max()
            if fast.numba:
                d = max(d, abs(p - ev(use_numba=True, lapse_trace="reduced")).max())
            report(13, "%s, inverse %s, reduced: numba, numpy and the sum of the "
                   "terms agree to %.1e; the default is the contracted form" % (
                       v, "divided" if divide else "undivided", d),
                   d <= 1e-13 and same(ev(), ev(lapse_trace="contracted"))
                   and not same(ev(), p))


def test12():
    """Parent and child, but every filled value is replaced by that of one
    large box at the same stage: the child must then equal the large box."""
    plain = bx.fill_edges
    for edge in ("shrink", "stages"):
        opt = bx.Options(edge=edge)
        big = block("hole", 0.0, AWAY, 0.05, 12 + 12 + 24, "chi")
        kept = []
        for _ in range(2):
            # Wrong values creep in from the outside by 12 points a step.
            big, _ = bx.rk4(big, 0.05, 0.0125, big.shape[-1] // 2 - 3, opt,
                            filler=lambda F, part, last: kept.append((last, F)))
        if edge == "shrink":
            kept = [x for x in kept if x[0]]
        calls = []

        def fill(F, parent, own, points, full=None):
            full = F.shape[-1] // 2
            true = bx.middle(kept[len(calls)][1], full)
            inner = bx.middle(F, own).copy()
            F[...] = true
            bx.middle(F, own)[...] = inner
            calls.append(1)
        N = nest(opt, 0.1, (20, 12), centre=AWAY)
        bx.fill_edges = fill
        try:
            N.advance()
        finally:
            bx.fill_edges = plain
        d = abs(bx.middle(N.b[1].F, 12) - bx.middle(big, 12)).max()
        report(12, "%s: %d fillings replaced, largest difference %.1e"
               % (edge, len(calls), d), d <= 1e-15
               and len(calls) == {"shrink": 2, "stages": 8}[edge])


def test11():
    """The filling of the edges by itself."""
    rng = np.random.default_rng(3)
    for points in (4, 6):
        # A polynomial of the highest exact degree along each axis, and of
        # second degree in time, at every edge point of a box.
        C = rng.normal(size=(3,) + (points,) * 3) / 4.0
        x = np.linspace(-1, 1, 2 * 20 + 1)

        def poly(at, t):
            V = [np.vander(at, points, increasing=True)] * 3
            q = np.einsum("tabc,ia,jb,kc->tijk", C, *V)
            return (q[0] + t * q[1] + t * t * q[2])[None]
        fine = np.linspace(-0.55, 0.55, 2 * 22 + 1) * 1.0       # half spacing
        bad = 0.0
        for theta in (0.25, 0.5, 0.75, 1.0):
            P = bx.in_time(poly(x, -1.0), poly(x, 0.0), poly(x, 1.0), theta)
            F = np.zeros((1, 45, 45, 45))
            true = poly(fine, theta)
            bx.fill_edges(F, P, 15, points)
            good = np.array_equal(bx.middle(F, 15), 0 * bx.middle(F, 15))
            bx.middle(F, 15)[...] = bx.middle(true, 15)
            bad = max(bad, abs(F - true).max())
        report(11, "%d points: polynomials of degree %d in space and 2 in time "
               "at the edge points: %.1e, own points untouched: %s"
               % (points, points - 1, bad, good), bad <= 1e-12 and good)
    for points in (4, 6):
        E = []
        for n in (1, 2):
            opt = bx.Options(edge="shrink", points=points)
            first = []
            N = nest(opt, 0.1 / n, (8 * n + 12, 12 * n), callbacks=(
                None, lambda j, b: first.append(b.F.copy())), centre=AWAY)
            N.advance()
            row = []
            for steps in (1, 2):
                full = 12 * n + 12
                true = one_box(0.05 / n, full + 12 * steps, opt, steps,
                               centre=AWAY)
                d = abs(first[steps] - bx.middle(true, full))
                d = bx.middle(d, 18 * n)        # the same region for both n
                bx.middle(d, 12 * n)[...] = 0.0
                row.append(d.max())
            E.append(row)
        o = [order(E[0][q], E[1][q]) for q in (0, 1)]
        report(11, "%d points: edge values against one large box: between two "
               "steps of the parent %.1e %.1e, order %.2f; at its end %.1e %.1e, "
               "order %.2f" % (points, E[0][0], E[1][0], o[0], E[0][1], E[1][1],
                               o[1]), o[0] >= 2.7 and o[1] >= 3.7)


def write_state(path, levels=3, own=20, h=0.2):
    import h5py
    import run
    with h5py.File(path, "w") as fh:
        fh.attrs["time"] = 0.0
        for k in range(levels):
            s = h / 2 ** k
            half = own + (10 if k < 2 else 3)
            big = block("hole", 0.0, (0, 0, 9.0), s, half + 12, "chi")
            E, v = bx.rk4(big, s, -0.25 * s, 0, bx.Options(eps=-0.1))
            g = fh.create_group("box%d" % k)
            for c in "xyz":
                g[c] = s * np.arange(-half, half + 1)
            g.attrs["h"], g.attrs["dt"] = s, 0.25 * s
            run.write_fields(g, bx.middle(big, half), "chi", half)
            run.write_fields(g.create_group("earlier"), bx.middle(E, v), "chi", half)


def test10():
    try:
        import h5py
    except ImportError:
        print("test 10 left out: h5py is not installed")
        return
    import run
    run.say = lambda *a: None
    top = os.environ.get("THIRDCALC_WORK", os.path.expanduser("~/scratch/thirdcalc"))
    os.makedirs(top, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=top) as d:
        state = os.path.join(d, "common.h5")
        write_state(state)
        work = ["--work", d]
        run.main(["rates", state])
        run.main(["rates", state, "--variable", "phi"])
        run.main(["hamiltonian", state])
        common = ["steps", state, "--own", "20"] + work
        run.main(common + ["--way", "a"])
        run.main(common + ["--way", "b", "--variable", "phi", "--edge", "shrink"])
        run.main(common + ["--way", "one", "--what", "own1", "--boxes", "1"])
        run.main(common + ["--way", "two", "--what", "own2", "coarse1",
                           "--boxes", "1:2"])
        # Interrupted after every piece of work, and continued.
        import boxes
        plain = boxes.Nest.advance

        def broken(self, after, start):
            def stop(q):
                after(q)
                if q - start == 3:
                    raise KeyboardInterrupt
            plain(self, stop, start)
        boxes.Nest.advance = broken
        stops = 0
        while True:
            try:
                run.main(common + ["--way", "again", "--save-minutes", "0"])
                break
            except KeyboardInterrupt:
                stops += 1
        boxes.Nest.advance = plain
        c = os.path.join(d, "c")
        op = lambda n: h5py.File(os.path.join(c, n + ".h5"), "r")
        with h5py.File(state, "r") as s, op("rates_chi") as r, op("rates_phi") as q:
            good = True
            for k in range(3):
                F = run.read_fields(s["box%d" % k], "chi")
                N = F.shape[-1]
                direct = fast.evaluate("rates", F, 3, N - 3, float(
                    s["box%d" % k].attrs["h"]), "chi")
                for n in range(eq.NF):
                    name = "chi" if n == 0 else eq.NAMES[n]
                    parts = [r[t]["box%d" % k][name][3:-3, 3:-3, 3:-3]
                             for t in eq.TERMS if name in r[t]["box%d" % k]]
                    whole = r["all/box%d" % k][name]
                    good &= whole.shape == (N,) * 3 and np.isnan(whole[2, 9, 9])
                    good &= same(whole[3:-3, 3:-3, 3:-3], direct[n])
                    good &= same(eq.total(parts), direct[n])
            good &= "phi" in q["all/box0"] and "chi" not in q["all/box0"]
            good &= "phi" not in r["all/box0"]
            report(10, "rates: the form, the sum and the values of a direct "
                   "calculation", bool(good))
        names = ["own1", "own2", "coarse1"]
        with op("own1_a") as x, op("own2_a") as y, op("coarse1_a") as z:
            good = (len(x) == 3 and sorted(y) == ["box1", "box2"] and len(z) == 3
                    and same(y["box1/trK"][...], z["box1/trK"][...])
                    and not same(y["box2/trK"][...], z["box2/trK"][...])
                    and "way" in x.attrs
                    and np.isfinite(z["box2/gxx"][...]).all()
                    and np.isnan(z["box0/gxx"][0, 0, 0])
                    and all({"phi", "chi", *eq.NAMES[1:], *"xyz"} == set(g[b])
                            for g in (x, y, z) for b in g))
            report(10, "steps: the boxes, the fields and the points without a "
                   "value as agreed", bool(good))
        good = True
        for n in names:
            with op(n + "_a") as x, op(n + "_again") as y:
                good &= all(same(x[b][f][...], y[b][f][...]) for b in x for f in x[b])
        report(10, "a run stopped and continued %d times gives the same files"
               % stops, bool(good) and stops > 2)
        with op("own1_a") as x, op("own1_b") as y, \
                op("own1_one_from_box1") as o, \
                op("own2_two_from_box1") as t, op("own2_a") as u:
            m = lambda f, r: bx.middle(f[None], r)[0]
            d = max(abs(m(x[b][f][...], 2) - m(y[b][f][...], 2)).max()
                    for b in x for f in x[b] if x[b][f].ndim == 3)
            good = same(m(o["box1/trK"][...], 2), m(x["box1/trK"][...], 2))
            e = abs(m(t["box2/trK"][...], 2) - m(u["box2/trK"][...], 2)).max()
            report(10, "ways a and b after one step differ by %.1e in the middle; "
                   "a box stepped alone equals the one in the nest in the middle; "
                   "parent and child alone: %.1e" % (d, e),
                   good and d < 1e-3 and e < 1e-6)


def timing():
    for v, edge in (("chi", "stages"), ("phi", "shrink")):
        opt = bx.Options(variable=v, edge=edge)
        N = nest(opt, 0.02, (32, 32))
        N.step(0, 0)
        for half in (0, 1):
            t = time.time()
            N.step(1, half)
            t = time.time() - t
        print("one step of one 65^3 box, %s, %s: %.1f s (%s)" % (
            v, edge, t, "numba" if fast.numba else "numpy"), flush=True)


if __name__ == "__main__":
    wanted = sys.argv[1:] or [str(n) for n in range(1, 14)] + ["timing"]
    for n in wanted:
        timing() if n == "timing" else globals()["test" + n]()
    bad = sum(not g for _, g in RESULTS)
    print("%d checks, %d failed" % (len(RESULTS), bad))
    sys.exit(bad > 0)
