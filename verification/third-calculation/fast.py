"""Turns the formulas of `equations.py` into fast code on a grid.

The formulas are followed once with symbols in place of numbers. Every
operation is written down, equal ones once only, and the list becomes a Python
function: a loop over points if numba is there, otherwise operations of numpy
on one layer of points at a time. Both do the same operations in the same order.

The difference formulas are here. They are the standard ones of fourth order
(B09, section IV: centred first and second derivatives, leaning advection, and
Kreiss-Oliger dissipation), obtained from Taylor series; the tests check each.
"""
import hashlib
import importlib.util
import os
import sys

import numpy as np

import equations as eq

try:
    import numba
except ImportError:
    numba = None

WHERE = os.environ.get("THIRDCALC_CACHE",
                       os.path.expanduser("~/scratch/thirdcalc/cache"))
RADIUS = 3      # points needed on each side of a point
AXES = range(3)


class Symbol:
    def __init__(self, rec, name):
        self.r, self.n = rec, name

    def _do(self, op, a, b):
        return self.r.operation(op, a, b)

    def __add__(self, o): return self._do("+", self, o)
    def __radd__(self, o): return self._do("+", o, self)
    def __sub__(self, o): return self._do("-", self, o)
    def __rsub__(self, o): return self._do("-", o, self)
    def __mul__(self, o): return self._do("*", self, o)
    def __rmul__(self, o): return self._do("*", o, self)
    def __truediv__(self, o): return self._do("/", self, o)
    def __rtruediv__(self, o): return self._do("/", o, self)
    def __neg__(self): return self._do("*", -1.0, self)


class Recorder:
    """Writes down operations; also the difference formulas on a grid."""

    def __init__(self):
        self.ops, self.memo = [], {}
        self.h12, self.h144 = Symbol(self, "h12"), Symbol(self, "h144")
        self.hh12 = Symbol(self, "hh12")
        self.ko = Symbol(self, "ko")
        self.eta = Symbol(self, "eta")

    def _new(self, key):
        if key not in self.memo:
            name = "t%d" % len(self.ops)
            self.ops.append((name,) + key)
            self.memo[key] = Symbol(self, name)
        return self.memo[key]

    def operation(self, op, a, b):
        if op == "*":
            for x, y in ((a, b), (b, a)):
                if isinstance(x, float) and x == 1.0:
                    return y
        a, b = (x.n if isinstance(x, Symbol) else repr(float(x))
                for x in (a, b))
        return self._new((op, a, b))

    def load(self, n, shift):
        return self._new(("load", n, tuple(shift)))

    def exp(self, x):
        return self._new(("exp", x.n, ""))

    def where_positive(self, s, a, b):
        return self._new(("where", s.n, (a.n, b.n)))

    # ---- what equations.py asks for
    def f(self, n):
        return self.load(n, (0, 0, 0))

    def along(self, n, a, k):
        s = [0, 0, 0]
        s[a] = k
        return self.load(n, s)

    def d1(self, n, a):
        u = lambda k: self.along(n, a, k)
        return (8.0 * (u(1) - u(-1)) - (u(2) - u(-2))) * self.h12

    def d2(self, n, a, b):
        if a == b:
            u = lambda k: self.along(n, a, k)
            return (16.0 * (u(1) + u(-1)) - (u(2) + u(-2))
                    - 30.0 * u(0)) * self.hh12
        # The product of two first derivatives.
        def first_a(kb):
            def u(ka):
                s = [0, 0, 0]
                s[a], s[b] = ka, kb
                return self.load(n, s)
            return 8.0 * (u(1) - u(-1)) - (u(2) - u(-2))
        return (8.0 * (first_a(1) - first_a(-1))
                - (first_a(2) - first_a(-2))) * self.h144

    def lean(self, n, a, side):
        # One point behind and three ahead, in the direction
        # `side` in which the shift points.
        u = lambda k: self.along(n, a, side * k)
        return float(side) * ((-3.0 * u(-1) - 10.0 * u(0) + 18.0 * u(1)
                               - 6.0 * u(2) + u(3)) * self.h12)

    def advect(self, n, beta):
        return eq.total(beta[a] * self.where_positive(
            beta[a], self.lean(n, a, 1), self.lean(n, a, -1)) for a in AXES)

    def dissipate(self, n):
        def sixth(a):
            u = lambda k: self.along(n, a, k)
            return ((u(3) + u(-3)) - 6.0 * (u(2) + u(-2))
                    + 15.0 * (u(1) + u(-1)) - 20.0 * u(0))
        return eq.total(sixth(a) for a in AXES) * self.ko   # eps / (64 h)


HEAD = '''"""Written by fast.py. Do not edit."""
import numpy as np
%s

def run(F, out, lo, hi, h, eps, eta):
    h12 = 1.0 / (12.0 * h)
    hh12 = 1.0 / (12.0 * h * h)
    h144 = 1.0 / (144.0 * h * h)
    ko = eps / (64.0 * h)
'''



def expression(op, load):
    _, kind, a, b = op
    if kind == "load":
        return load(a, b)
    return "%s %s %s" % (a, kind, b)


def source_numba(rec, results):
    shifts = sorted({o[3] for o in rec.ops if o[1] == "load"})
    fields = sorted({o[2] for o in rec.ops if o[1] == "load"})
    num = {s: i for i, s in enumerate(shifts)}
    L = [HEAD % "import numba\n\n\n@numba.njit(cache=True, error_model='numpy')"]
    L.append("    ny, nz = F.shape[2], F.shape[3]")
    for n in fields:
        L.append("    F%d = F[%d].ravel()" % (n, n))
    for s in shifts:
        L.append("    o%d = np.uint64(np.int64((%d * ny + %d) * nz + %d))"
                 % ((num[s],) + s))
    L += ["    for i in range(lo, hi):", "        for j in range(lo, hi):",
          "            for k in range(lo, hi):",
          "                p = np.uint64((i * ny + j) * nz + k)"]
    pad = " " * 16
    for op in rec.ops:
        if op[1] == "exp":
            e = "np.exp(%s)" % op[2]
        elif op[1] == "where":
            e = "(%s if %s > 0.0 else %s)" % (op[3][0], op[2], op[3][1])
        else:
            e = expression(op, lambda n, s: "F%d[p + o%d]" % (n, num[s]))
        L.append(pad + "%s = %s" % (op[0], e))
    for m, r in enumerate(results):
        L.append(pad + "out[%d, i - lo, j - lo, k - lo] = %s" % (m, r.n))
    return "\n".join(L) + "\n"


def source_numpy(rec, results):
    last = {}
    for q, op in enumerate(rec.ops):
        used = [op[2], op[3]] if op[1] != "where" else [op[2], *op[3]]
        if op[1] != "load":
            for x in used:
                last[x] = q
    keep = {r.n for r in results}
    L = [HEAD % "", "    for i in range(lo, hi):"]
    pad = " " * 8

    def load(n, s):
        return ("F[%d, i + %d, lo + %d:hi + %d, lo + %d:hi + %d]"
                % (n, s[0], s[1], s[1], s[2], s[2]))
    for q, op in enumerate(rec.ops):
        if op[1] == "exp":
            e = "np.exp(%s)" % op[2]
        elif op[1] == "where":
            e = "np.where(%s > 0.0, %s, %s)" % (op[2], op[3][0], op[3][1])
        else:
            e = expression(op, load)
        L.append(pad + "%s = %s" % (op[0], e))
        for m, r in enumerate(results):
            if r.n == op[0]:
                L.append(pad + "out[%d, i - lo] = %s" % (m, r.n))
        used = [op[2], op[3]] if op[1] != "where" else [op[2], *op[3]]
        gone = sorted({x for x in used if isinstance(x, str) and x[:1] == "t"
                       and last.get(x) == q})
        gone += [op[0]] if op[0] in keep and op[0] not in last else []
        if op[1] != "load" and gone:
            L.append(pad + "del " + ", ".join(gone))
    return "\n".join(L) + "\n"


_ready = {}


def program(what, variable, divide, use_numba=None, lapse_trace="contracted"):
    """A function run(F, out, lo, hi, h, eps, eta). `what`: "rates" (the sums),
    "terms" (every term, see `term_list`), or "hamiltonian" with its two forms."""
    if use_numba is None:
        # The list of all terms is needed once a file: not worth compiling.
        use_numba = numba is not None and what == "rates"
    if use_numba and numba is None:
        raise RuntimeError("numba is not installed")
    key = (what, variable, divide, use_numba, lapse_trace)
    if key in _ready:
        return _ready[key]
    rec = Recorder()
    if what.startswith("hamiltonian"):
        results = [eq.hamiltonian(rec, variable, divide, c)
                   for c in ("evolved", "metric")]
    else:
        T = eq.rates(rec, variable, divide, rec.eta, lapse_trace)
        results = (eq.summed(T) if what == "rates"
                   else [T[t][n] for t, n in term_list(variable)])
    text = (source_numba if use_numba else source_numpy)(rec, results)
    tag = hashlib.sha256(text.encode()).hexdigest()[:12]
    name = "%s_%s_%s_%s_%s" % (what, variable, "div" if divide else "cof",
                               "numba" if use_numba else "numpy", tag)
    os.makedirs(WHERE, exist_ok=True)
    path = os.path.join(WHERE, name + ".py")
    if not os.path.exists(path):
        with open(path + ".part", "w") as fh:
            fh.write(text)
        os.rename(path + ".part", path)
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    _ready[key] = mod.run
    return mod.run


def term_list(variable):
    """(term, field number) for every entry, in the order of `terms`."""
    class Nothing(Recorder):
        pass
    T = eq.rates(Nothing(), variable, True, 1.0)
    return [(t, n) for t in eq.TERMS for n in range(eq.NF) if n in T[t]]


def evaluate(what, F, lo, hi, h, variable, divide=True, eps=0.1, eta=1.0,
             use_numba=None, out=None, lapse_trace="contracted"):
    """Values at the points lo <= index < hi along every axis."""
    count = {"rates": eq.NF, "hamiltonian": 2}.get(what) or len(term_list(variable))
    if out is None:
        out = np.empty((count,) + (hi - lo,) * 3)
    with np.errstate(all="ignore"):
        program(what, variable, divide, use_numba, lapse_trace)(
            F, out, lo, hi, float(h), float(eps), float(eta))
    return out
