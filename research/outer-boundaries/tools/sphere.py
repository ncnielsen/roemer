"""Z4c linearised about flat space in spherical symmetry, with the outer conditions to compare (plan, section 8, part "Sphere").

Fields: phi = chi - 1, a = alpha - 1, K = K-hat, T = Theta, and the radial parts b of beta^i, G of Gamma-tilde^i (v^i = v x^i/r),
g and A: the rr parts of the trace-free gamma-tilde - delta and A-tilde (the angular parts are -1/2 of them)."""
import numpy as np
import scipy.sparse as sp
from forms import Form, assemble, rk4
from ops import Line

NAMES = ["phi", "a", "K", "T", "b", "G", "g", "A"]
PARITY = dict(phi=1, a=1, K=1, T=1, b=-1, G=-1, g=1, A=1)
MU, ETA, KO = 0.75, 2.0, 0.1


def build(n, r_out, bc, family="sbp"):
    """bc: E1, E2 (specification of 0.18), today, today3 (power 3 in the band, not 1), today-K (K-hat at speed sqrt 2 too), B, B1 (K-hat at speed 1), C1, D. Returns the matrix, the constraint forms and the line."""
    ln = Line(n, r_out, family)
    r = ln.x
    inv = sp.diags(1 / r)
    f = {k: Form({k: ln.I}) for k in NAMES}
    d = lambda k: Form({k: ln.d1[PARITY[k]]})
    dd = lambda k: Form({k: ln.d2[PARITY[k]]})
    over = lambda q, p=1: Form({k: sp.diags(r**-float(p)) @ m for k, m in q.t.items()})
    lap = lambda k: dd(k) + 2 * over(d(k))
    hess = lambda k: (2 / 3) * (dd(k) - over(d(k)))                 # trace-free Hessian, rr
    div = lambda k: d(k) + 2 * over(f[k])
    ddiv = lambda k: dd(k) + 2 * over(d(k)) - 2 * over(f[k], 2)       # gradient of the divergence
    rhs = {
        "phi": (2 / 3) * (f["K"] + 2 * f["T"] - div("b")),
        "a": -2 * f["K"],
        "K": -lap("a"),
        "T": 0.5 * div("G") + lap("phi"),
        "b": MU * f["G"] - ETA * f["b"],
        "G": (4 / 3) * ddiv("b") - (4 / 3) * d("K") - (2 / 3) * d("T"),
        "g": -2 * f["A"] + (4 / 3) * (d("b") - over(f["b"])),
        "A": -hess("a") - 0.5 * (lap("g") - 6 * over(f["g"], 2)) + (2 / 3) * (d("G") - over(f["G"])) + 0.5 * hess("phi"),
    }
    divg = d("g") + 3 * over(f["g"])
    Z = 0.5 * (f["G"] - divg)
    M = d("A") + 3 * over(f["A"]) - (2 / 3) * (d("K") + 2 * d("T"))
    H = dd("g") + 5 * over(d("g")) + 3 * over(f["g"], 2) + 2 * lap("phi")
    cons = [H, M, f["T"], Z]
    ko = (lambda k: ln.ko0[PARITY[k]]) if bc[:5] == "today" or bc == "E2" else (lambda k: ln.ko[PARITY[k]])
    bulk = dict(rhs)
    dissipated = {k: rhs[k] + KO * Form({k: ko(k)}) for k in NAMES}
    somm = lambda k, v=1.0: (-v) * (d(k) + over(f[k]))
    if bc[:5] == "today":
        band = 3
        w = np.zeros(n); w[-band:] = 1
        j = n - band - 1
        for k in NAMES:
            s = somm(k, np.sqrt(2) if k == "a" or (k == "K" and bc == "today-K") else 1.0)
            pick = sp.csr_matrix(((r[j] / r[-band:]) ** (3 if bc == "today3" else 1), (range(n - band, n), [j] * band)), shape=(n, n))
            rhs[k] = dissipated[k].at(1 - w) + s.at(w) + (dissipated[k] - s).left(pick)
    elif bc in ("E1", "E2"):                  # Gamma-tilde has its part along the radius only: speed 1
        band = 1 if bc == "E1" else 3
        w = np.zeros(n); w[-band:] = 1
        for k in NAMES:
            want = somm(k, np.sqrt(2) if k == "K" else 1.0) if k in ("K", "T", "G", "A") else bulk[k]
            rhs[k] = dissipated[k].at(1 - w) + (want + KO * Form({k: ko(k)}) if bc == "E1" else want).at(w)
    else:
        w = np.zeros(n); w[-1] = 1
        for k in NAMES:
            rhs[k] = dissipated[k]
        dk = lambda k: KO * Form({k: ko(k)})
        rhs["K"] = rhs["K"].at(1 - w) + (somm("K", 1.0 if bc == "B1" else np.sqrt(2)) + dk("K")).at(w)
        rhs["G"] = rhs["G"].at(1 - w) + (somm("G") + dk("G")).at(w)
        rhs["T"] = rhs["T"].at(1 - w) + (somm("T") + dk("T")).at(w)
        if bc in ("B", "B1"):
            rhs["A"] = rhs["A"].at(1 - w) + (somm("A") + dk("A")).at(w)
        else:
            C = M + d("T") + Z.left(ln.d1[-1]) + over(Z)
            rhs["A"] = rhs["A"] - {"C1": 1.0, "D": 2.0}[bc] * C.at(w)
    return assemble([rhs[k] for k in NAMES], NAMES, n), assemble(cons, NAMES, n), ln


def pulse(ln):
    u = np.zeros((len(NAMES), ln.n))
    u[0] = np.exp(-ln.x**2 / 2)
    return u.ravel()


def norm(c, ln, rmax):
    c = c.reshape(4, -1)
    w = ln.h * ln.x**2 * (ln.x <= rmax)
    return np.sqrt((w * (c**2).sum(0)).sum())


def run(n, r_out, bc, t_end, family="sbp", u0=None, every=1):
    m, cm, ln = build(n, r_out, bc, family)
    dt = ln.h / 4
    out = []
    u = pulse(ln) if u0 is None else u0
    rk4(m, u, dt, int(round(t_end / dt)), every, lambda t, v: out.append((t, norm(cm @ v, ln, 0.8 * r_out), v.copy())))
    return out, cm, ln
