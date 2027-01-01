"""One Runge-Kutta step of a box, and nested boxes with steps in step.

A box has `2 own + 1` points of its own an axis and some edge points beyond
them. Points are counted from the middle: i = -own ... own. Every box has the
same middle, half the spacing and half the step of its parent, so that its
point 2i is the parent's point i. Points without a right value hold NaN.

Two ways at the edge (`Options.edge`):
  "stages"  three edge points, filled from the parent after every stage
  "shrink"  twelve edge points, filled after every whole step; during the
            stages the region with right values shrinks by three points a stage
The coarsest box has no parent and always shrinks.
"""
from dataclasses import dataclass

import numpy as np

import equations as eq
import fast

STAGES = 4
MET = [1, 2, 3, 4, 5, 6]
CUR = [7, 8, 9, 10, 11, 12]
DOUBLE = [1.0, 2.0, 2.0, 1.0, 2.0, 1.0]


@dataclass
class Options:
    variable: str = "chi"            # "chi" or "phi"
    edge: str = "stages"             # "stages" or "shrink"
    trace: str = "never"             # trace of A removed: never, stage, step
    unit_det: bool = False           # determinant set to 1 after a whole step
    edges_too: bool = False          # the two above also at filled edge points
    divide: bool = True              # inverse metric divided by determinant
    lapse_trace: str = "contracted"  # or "reduced", see equations.py
    points: int = 4                  # points an axis of the interpolation
    leave_out: int = 0               # parent layers at a child's edge not copied
    fill_again: bool = False         # edges filled again after the copying
    eps: float = 0.1
    eta: float = 1.0
    courant: float = 0.25
    use_numba: object = None

    @property
    def width(self):
        return {"stages": fast.RADIUS, "shrink": STAGES * fast.RADIUS}[self.edge]

    def check(self):
        assert self.variable in ("chi", "phi") and self.points in (4, 6)
        assert self.trace in ("never", "stage", "step")
        assert self.lapse_trace in ("contracted", "reduced")


def middle(F, r):
    """View of the points |i| <= r of an array centred on its middle."""
    c = F.shape[-1] // 2
    if r > c:
        raise ValueError("the array has only %d points beside its middle" % c)
    s = slice(c - r, c + r + 1)
    return F[..., s, s, s]


def blank_outside(F, r):
    """NaN at every point with |i| > r."""
    c = F.shape[-1] // 2
    a, b = max(c - r, 0), c + r + 1
    for ax in range(3):
        at = [slice(None)] * 4
        at[1 + ax] = slice(0, a)
        F[tuple(at)] = np.nan
        at[1 + ax] = slice(b, None)
        F[tuple(at)] = np.nan


def set_unit_determinant(F):
    """g_ij -> g_ij det^(-1/3), so that det g = 1 (BS below 11.33)."""
    g = [[F[n] for n in row] for row in eq.METRIC]
    c = eq.inverse(g, False)
    det = g[0][0] * c[0][0] + g[0][1] * c[0][1] + g[0][2] * c[0][2]
    F[1:7] *= np.cbrt(det) ** -1


def remove_trace(F):
    """A_ij -> A_ij - g_ij g^kl A_kl / 3 (BS below 11.53)."""
    gu = eq.inverse([[F[n] for n in row] for row in eq.METRIC], True)
    tr = eq.total(w * gu[i][j] * F[n]
                  for w, n, (i, j) in zip(DOUBLE, CUR, eq.PAIRS)) / 3.0
    for m, n in zip(MET, CUR):
        F[n] -= F[m] * tr


# --------------------------------------------------------------- interpolation
def midpoint_weights(points):
    """Lagrange weights for the middle between two points."""
    x = np.arange(points) - (points / 2 - 1) - 0.5
    return [float(np.prod([-x[m] / (x[q] - x[m]) for m in range(points) if m != q]))
            for q in range(points)]


def refine_axis(C, axis, c0, a, b, points):
    """Values at the fine points a ... b along one axis. C has coarse values,
    the first of them at the coarse index c0. Points that coincide are copied."""
    C = np.moveaxis(C, axis, 1)
    out = np.empty((C.shape[0], b - a + 1) + C.shape[2:])
    even = np.arange(a + (a % 2), b + 1, 2)
    if len(even):
        s = even[0] // 2 - c0
        out[:, even[0] - a::2] = C[:, s:s + len(even)]
    odd = np.arange(a + 1 - (a % 2), b + 1, 2)
    if len(odd):
        acc = 0.0
        for q, w in enumerate(midpoint_weights(points)):
            s = (odd[0] - 1) // 2 - c0 - (points // 2 - 1) + q
            if s < 0:
                raise ValueError("the parent does not reach far enough")
            acc = acc + w * C[:, s:s + len(odd)]
        out[:, odd[0] - a::2] = acc
    return np.moveaxis(out, 1, axis)


def needed(a, b, points):
    """Coarse points needed for the fine ones a ... b."""
    lo, hi = a // 2, -((-b) // 2)
    if a % 2:
        lo -= points // 2 - 1
    elif a < b:
        lo = min(lo, (a + 1) // 2 - (points // 2 - 1))
    if b % 2:
        hi += points // 2 - 1
    elif a < b:
        hi = max(hi, b // 2 + points // 2 - 1)
    return lo, hi


def shell(own, full):
    """Six blocks that together are the points own < max|i| <= full."""
    w, o = (-full, full), (-own, own)
    for lo, hi in ((-full, -own - 1), (own + 1, full)):
        yield (lo, hi), w, w
    for lo, hi in ((-full, -own - 1), (own + 1, full)):
        yield o, (lo, hi), w
    for lo, hi in ((-full, -own - 1), (own + 1, full)):
        yield o, o, (lo, hi)


def parent_reach(full, points):
    return needed(-full, full, points)[1]


def fill_edges(F, parent, own, points, full=None):
    """Fills the points own < max|i| <= full of F from `parent`, an array
    about the same middle."""
    c, cp = F.shape[-1] // 2, parent.shape[-1] // 2
    full = c if full is None else full
    for block in shell(own, full):
        reach = [needed(a, b, points) for a, b in block]
        if min(lo + cp for lo, _ in reach) < 0 or \
                max(hi + cp for _, hi in reach) > 2 * cp:
            raise ValueError("the parent does not reach far enough")
        V = parent[(slice(None),) + tuple(slice(lo + cp, hi + cp + 1)
                                          for lo, hi in reach)]
        for ax in range(3):
            V = refine_axis(V, 1 + ax, reach[ax][0], *block[ax], points)
        F[(slice(None),) + tuple(slice(a + c, b + c + 1) for a, b in block)] = V


def in_time(before, begin, end, theta):
    """The parent between its begin (theta = 0) and its end (1): quadratic
    through the values at -1, 0 and 1, or linear without `before`."""
    if theta == 1.0:
        return end
    if before is None:
        return (1.0 - theta) * begin + theta * end
    return (0.5 * theta * (theta - 1.0) * before + (1.0 - theta * theta) * begin
            + 0.5 * theta * (theta + 1.0) * end)


# ------------------------------------------------------------------ one step
def rates(F, h, opt, r):
    """The rates at the points |i| <= r."""
    c = F.shape[-1] // 2
    return fast.evaluate("rates", F, c - r, c + r + 1, h, opt.variable,
                         opt.divide, opt.eps, opt.eta, opt.use_numba,
                         lapse_trace=opt.lapse_trace)


def rk4(F, h, dt, own, opt, filler=None, valid=None):
    """The state after one classical Runge-Kutta step of fourth order.
    With `filler(G, theta)` the edges are filled after every stage (theta is
    the part of the step that has passed); without it the region with right
    values shrinks from |i| <= valid. Returns the state and the new `valid`."""
    c = F.shape[-1] // 2
    R = fast.RADIUS
    valid = c if valid is None else valid
    shrink = filler is None
    r = valid - R if shrink else own
    if r < 0 or (not shrink and valid < own + R):
        raise ValueError("too few points for a step")
    total = np.zeros((eq.NF,) + (2 * r + 1,) * 3) if not shrink else None
    G = F
    for stage, (part, weight) in enumerate(((0.5, 1.0), (0.5, 2.0), (1.0, 2.0),
                                            (None, 1.0))):
        if shrink:
            r = valid - R * (stage + 1)
            if r < 0:
                raise ValueError("too few points for a step")
            total = (np.zeros((eq.NF,) + (2 * r + 1,) * 3) if total is None
                     else middle(total, r))
        k = rates(G, h, opt, r)
        total += weight * k
        new = np.full_like(F, np.nan)
        inner = middle(new, r)
        if part is not None:
            np.multiply(k, part * dt, out=inner)
        else:
            np.multiply(total, dt / 6.0, out=inner)
            part = 1.0
        inner += middle(F, r)
        last = stage == STAGES - 1
        if last and opt.unit_det:
            set_unit_determinant(inner)
        if opt.trace == "stage" or (last and opt.trace == "step"):
            remove_trace(inner)
        if filler is not None:
            filler(new, part, last)
        G = new
    return G, (r if shrink else c)


# ------------------------------------------------------------- nested boxes
class Box:
    def __init__(self, F, h, dt, own, earlier=None):
        self.F, self.h, self.dt, self.own = F, h, dt, own
        self.earlier = earlier          # one own step before F
        self.begin = None               # F before its last step
        self.before = None              # one step before `begin`
        self.valid = F.shape[-1] // 2
        self.steps = 0
        self.time = 0.0


class Nest:
    """Boxes from the coarsest to the finest. `on_step(k, box)` is called when
    a box has finished a step and its child, if it has one, has caught up and
    has been copied into it. `after_own(k, box)` is called just before the
    child starts."""

    def __init__(self, boxes, opt, on_step=None, after_own=None):
        opt.check()
        self.b, self.opt = boxes, opt
        self.on_step, self.after_own = on_step, after_own
        self.linear = set()         # boxes whose parent had no earlier values

    def parent_at(self, k, theta_parent):
        """Parent of box k, as much as its edges need, between its steps."""
        p = self.b[k - 1]
        need = parent_reach(self.b[k].F.shape[-1] // 2, self.opt.points)
        cut = lambda A: None if A is None else middle(A, need)
        if theta_parent != 1.0 and p.before is None:
            self.linear.add(k)
        return in_time(cut(p.before), cut(p.begin), cut(p.F), theta_parent)

    def finish_edges(self, k, F, last=True):
        """The option `edges_too`: constraints also at filled points."""
        if self.opt.edges_too:
            own = self.b[k].own
            E = F.copy()
            if self.opt.unit_det and last:
                set_unit_determinant(E)
            if self.opt.trace != "never":
                remove_trace(E)
            keep = middle(F, own).copy()
            F[...] = E
            middle(F, own)[...] = keep

    def step(self, k, half):
        """One own step of box k. `half`: its first (0) or second (1) within
        the parent's step."""
        b, opt = self.b[k], self.opt

        def fill(F, part, last=True):
            parent = self.parent_at(k, 0.5 * (half + part))
            fill_edges(F, parent, b.own, opt.points)
            if last or opt.trace == "stage":
                self.finish_edges(k, F, last)

        stages = k > 0 and opt.edge == "stages"
        new, valid = rk4(b.F, b.h, b.dt, b.own, opt,
                         filler=fill if stages else None,
                         valid=None if k > 0 else b.valid)
        if k > 0 and not stages:
            if valid < b.own:
                raise ValueError("box %d has too few edge points" % k)
            blank_outside(new, b.own)
            fill(new, 1.0)
            valid = new.shape[-1] // 2
        b.before = b.begin if b.steps else b.earlier
        b.begin, b.F, b.valid = b.F, new, valid
        b.steps += 1
        b.time += b.dt

    def copy_to_parent(self, k):
        """Child points that coincide with parent points replace them."""
        child, p = self.b[k], self.b[k - 1]
        r = child.own // 2 - self.opt.leave_out
        if r >= 0:
            middle(p.F, r)[...] = middle(child.F, 2 * r)[:, ::2, ::2, ::2]

    def fill_all_again(self, first):
        """Edges of box `first` and of everything inside it, from the parents
        as they are now."""
        for m in range(first, len(self.b)):
            F = self.b[m].F
            need = parent_reach(F.shape[-1] // 2, self.opt.points)
            fill_edges(F, middle(self.b[m - 1].F, need), self.b[m].own,
                       self.opt.points)
            self.finish_edges(m, F)

    def schedule(self, k=0, half=0):
        """The order of the work in one step of box k and two of everything
        inside it, the parent always first."""
        yield "step", k, half
        if k + 1 < len(self.b):
            yield from self.schedule(k + 1, 0)
            yield from self.schedule(k + 1, 1)
            yield "copy", k + 1, 0
        yield "done", k, half

    def advance(self, after=None, start=0):
        """One step of the coarsest box. `after(q)` is called when piece q of
        the schedule is done; `start` skips pieces that a saved state has."""
        for q, (what, k, half) in enumerate(self.schedule()):
            if q < start:
                continue
            if what == "step":
                self.step(k, half)
                if self.after_own:
                    self.after_own(k, self.b[k])
            elif what == "copy":
                self.copy_to_parent(k)
                if self.opt.fill_again:
                    self.fill_all_again(k)
            elif self.on_step:
                self.on_step(k, self.b[k])
            if after:
                after(q)
