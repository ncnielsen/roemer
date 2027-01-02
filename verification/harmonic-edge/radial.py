"""Check R of PLAN.md: the edge of the specification for a hole at rest, l = 0, in the second-order form, with the equations of ../radial-model.

    python3 radial.py RADIAL_MODEL_FOLDER FILE       one line of numbers per case, as JSON, and the verdict on the screen
"""
import json
import sys

sys.path.insert(0, sys.argv[1])
from model import *  # noqa: E402,F403

NEUTRAL = 1e-5
SYMMETRIC = lambda X: 0.5 * (X + np.swapaxes(X, 1, 2))


def change(hole, u, du, ddu, more, given=None, derived=0.0):
    """Sections 3 and 4 of the specification: d_t Q with the edge, at every r given (used at the last one). Also K_a and the wave part."""
    r = hole.r
    q, dq, Q, dQ = u[:, :4], du[:, :4], u[:, 4:], du[:, 4:]
    rate = rhs_second(hole, u, du, ddu)[:, 4:]
    sp = Split(sym(q))
    psi, up = sp.psi, sp.up
    p = grad(q, dq, r)
    dp = np.concatenate([ddu, (dq[:, 1] / r - q[:, 1] / r**2)[:, None], ((dq[:, 2] - dq[:, 3]) / r - (q[:, 2] - q[:, 3]) / r**2)[:, None]], 1)
    d4 = np.concatenate([sym(Q)[:, None], tens3(p)], 1)                    # d_c psi_ab
    dd = np.zeros((len(r), 4, 4, 4, 4), np.result_type(u, du, ddu, rate))   # d_c d_e psi_ab
    dd[:, 0, 0] = sym(rate)
    dd[:, 0, 1:] = dd[:, 1:, 0] = tens3(grad(Q, dQ, r))
    dd[:, 1:, 1:] = dtens3(p, dp, r)
    nl = np.zeros((len(r), 4), dd.dtype)
    nl[:, 1] = 1 / np.sqrt(sp.gup[:, 0, 0])                                # n_i = x_i/|x|
    nu = np.zeros_like(nl)
    nu[:, 1:] = e('nij,nj->ni', sp.gup, nl[:, 1:])
    d, m = sp.tu + nu, sp.tu - nu
    low = lambda v: e('nab,nb->na', psi, v)
    dl, ml, tl, ncl = low(d), low(m), low(sp.tu), low(nu)
    P = psi + e('na,nb->nab', tl, tl) - e('na,nb->nab', ncl, ncl)
    mix = e('nac,ncb->nab', up, P)                                          # P^a_b
    G3 = christoffel(d4)
    C = hole.H + e('nbc,nabc->na', up, G3)
    dup = -e('nbm,nek,ncmk->ncbe', up, up, d4)
    dG3 = 0.5 * (e('ncbae->ncabe', dd) + e('nceab->ncabe', dd) - dd)
    dC = hole.dH + e('ncbe,nabe->nca', dup, G3) + e('nbe,ncabe->nca', up, dG3)
    K = e('nc,nca->na', d, dC) + C * (1 / r + more)[:, None]
    K = K + (0.5 * derived * hole.g0)[:, None] * (C - tl * e('nc,nc->n', d, C)[:, None])    # (the amended condition, section 10)
    G = -(e('nc,ne,nceab->nab', d, d, dd) + (4 / r)[:, None, None] * e('nc,ncab->nab', d, d4) + (2 / r**2)[:, None, None] * psi)
    if given is not None:
        G = G - given
    g = e('nab,nb->na', G, d)
    dot = lambda a, b: e('na,na->n', a, b)[:, None, None]
    outer = lambda a, b: e('na,nb->nab', a, b)
    gP, KP = e('nca,nc->na', mix, g), e('nca,nc->na', mix, K)
    D = (0.25 * (dot(g, d) * outer(ml, ml) + 2 * dot(g, m) * SYMMETRIC(outer(ml, dl)) + 2 * dot(K, m) * outer(dl, dl))
         - SYMMETRIC(outer(ml, gP)) - 2 * SYMMETRIC(outer(dl, KP)) + P * dot(K, d))
    # (the wave part: nothing for l = 0, as a tensor on the sphere without trace has no radial function)
    a, bn = sp.N, e('ni,ni->n', sp.shift, nl[:, 1:])
    D = (0.5 * a * (a + bn))[:, None, None] * D
    return rate + np.stack([D[:, 0, 0], D[:, 0, 1], D[:, 1, 1], D[:, 2, 2]], 1), K, G


class Edge(Case):
    """The second-order system with the edge at the last point; no other condition."""

    def __init__(s, grid, damping, more=lambda g0: 0.0 * g0, derived=0.0):
        r, n = grid.r, len(grid.r)
        a, b, rho = DAMPING[damping]
        s.grid, s.r, s.edge, s.second, s.m, s.n = grid, r, "new", True, 8, n
        s.hole = h = Hole(r, 1.0, a, b, rho)
        u, du, ddu = h.second()
        J, K, P = linearise(lambda *x: rhs_second(h, *x), u, du, ddu)
        o = n - 1
        last = Hole(r[-1:], 1.0, a, b, rho)
        x = last.second()
        extra = more(last.g0)
        s.exact = change(last, *x, extra, derived=derived)
        given = s.exact[2]
        new = linearise(lambda *y: change(last, *y, extra, given, derived)[0], *x)
        for A, N in zip((J, K, P), new):
            A[o, 4:] = N[0]
        P = np.concatenate([P, 0 * P], 2)
        P0 = np.zeros_like(P)
        for q in range(4):
            P0[:o, 4 + q, q] = -Split(sym(u[:, :4])).shift[:o, 0] ** 2
        L = s._block(J) + s._block(K, grid.D) + s._block(P - P0, grid.D2) + s._block(P0, grid.Dshift)
        if grid.KO is not None:
            L += np.kron(np.eye(8), grid.KO)
        s.C = linearise(lambda *y: constraint_second(h, *y), u, du)
        s.scale = np.sqrt(s._norm2(lambda R: s._exact(h, R)))
        s.L, s.T, s.R = L, np.eye(8 * n), np.eye(8 * n)


def leading(c, count=6):
    w, V = c.modes()
    flat = np.abs(w) < NEUTRAL
    rows = []
    for k in [k for k in np.where(~flat)[0] if w[k].imag >= -1e-12]:
        m = c.measures(V[:, k])
        rows.append(dict(rate=w[k].real, freq=w[k].imag, kappa=m["kappa"], peak=m["peak"], half=m["half"]))
        if len(rows) >= count and any(x["kappa"] > 0.01 for x in rows):
            break
    return dict(neutral=[abs(z) for z in w[flat]], modes=rows)


def main(path):
    for g in (0.5, 2.0):
        DAMPING[f"{g}"] = (lambda r, g=g: g + 0 * r, lambda r: 1 + 0 * r, 0.0)
    out, rows = open(path, "w"), {}
    for name, more in (("1/r", lambda g0: 0 * g0), ("1/r + gamma0/2", lambda g0: 0.5 * g0)):
        for damping in ("D1", "0.5", "2.0", "D2"):
            for R in (32.0, 48.0):
                for N in (64, 96):
                    c = Edge(Cheb(N, 1.5, R), damping, more)
                    if damping == "D1" and N == 64:
                        print(f"exact hole, K_a = ({name}) ..., R = {R}: |K_a| {np.abs(c.exact[1]).max():.1e}", flush=True)
                    row = leading(c)
                    rows[name, damping, R, N] = row
                    out.write(json.dumps(dict(edge=name, damping=damping, R=R, N=N, **row), default=float) + "\n")
                    out.flush()
                    lead, breaks = row["modes"][0], next((x for x in row["modes"] if x["kappa"] > 0.01), None)
                    print(f"{name:15s} {damping:4s} R {R} N {N}: neutral {len(row['neutral'])}; leading {lead['rate']:+.3e} {lead['freq']:+.3e}i kappa {lead['kappa']:.1e} half {lead['half']:.1f};"
                          + (f" slowest that breaks the constraints {breaks['rate']:+.3e} {breaks['freq']:+.3e}i" if breaks else ""), flush=True)
    for R in (32.0,):
        for N in (64, 96):
            lead = leading(Case(Cheb(N, 1.5, R), "E1", "D1"))["modes"][0]
            print(f"R3 held edge, R {R}, N {N}: growth time {1 / lead['rate']:.1f} (440 to 5 %), period {2 * np.pi / abs(lead['freq']):.0f}", flush=True)


if __name__ == "__main__":
    main(sys.argv[2])
