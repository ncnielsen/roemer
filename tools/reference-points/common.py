"""What the programs of this folder share: numbers with 50 digits, random numbers from a seed, small tensor algebra, and the
data file (format: README.md)."""
import os
import random
import numpy as np
import mpmath as mp

mp.mp.dps = 50
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.environ.get("REFERENCE_POINTS_OUT", os.path.join(HERE, "../../solver/tests/reference_points"))
R3, R4 = range(3), range(4)
S6 = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)]
PAIRS = [(0, 0), (0, 1), (0, 2), (0, 3), (1, 1), (1, 2), (1, 3), (2, 2), (2, 3), (3, 3)]


class Random(random.Random):
    """Random doubles. The answers are computed from exactly these doubles, so nothing is lost where they are the input."""

    def uni(self, a, b, shape=()):
        return np.array([self.uniform(a, b) for _ in range(int(np.prod(shape)))], dtype=float).reshape(shape)

    def nor(self, s, shape=()):
        return np.array([self.gauss(0.0, s) for _ in range(int(np.prod(shape)))], dtype=float).reshape(shape)

    def sym(self, s, shape=()):
        """symmetric 4 x 4 blocks"""
        m = self.nor(s, shape + (4, 4))
        return 0.5 * (m + np.swapaxes(m, -1, -2))


def big(a):
    """An array (or a number) of doubles as 50-digit numbers, exactly."""
    a = np.asarray(a)
    if a.dtype == object:
        return a
    out = np.empty(a.shape, dtype=object)
    for i in np.ndindex(a.shape):
        out[i] = mp.mpf(float(a[i]))
    return out


def zeros(*shape):
    return big(np.zeros(shape))


def es(spec, *ops):
    """einsum, two factors at a time (the sums of the 4 x 4 tensors are long)."""
    return np.einsum(spec, *ops, optimize=False)


def outer(a, b):
    return np.multiply.outer(a, b)


def inverse(m):
    """The inverse and the determinant, by Gauss elimination with pivots."""
    n = len(m)
    a = [list(m[i]) + [mp.mpf(int(i == j)) for j in range(n)] for i in range(n)]
    det = mp.mpf(1)
    for c in range(n):
        p = max(range(c, n), key=lambda r: abs(a[r][c]))
        if p != c:
            a[c], a[p] = a[p], a[c]
            det = -det
        det *= a[c][c]
        f = 1 / a[c][c]
        a[c] = [x * f for x in a[c]]
        for r in range(n):
            if r != c and a[r][c] != 0:
                f = a[r][c]
                a[r] = [x - f * y for x, y in zip(a[r], a[c])]
    out = np.empty((n, n), dtype=object)
    for i in range(n):
        for j in range(n):
            out[i, j] = a[i][n + j]
    return out, det


def full3(s):
    m = np.empty((3, 3), dtype=object)
    for v, (i, j) in zip(s, S6):
        m[i, j] = m[j, i] = v
    return m


def full4(v):
    """[..., 10] to [..., 4, 4]"""
    m = np.empty(v.shape[:-1] + (4, 4), dtype=object)
    for k, (a, b) in enumerate(PAIRS):
        m[..., a, b] = v[..., k]
        m[..., b, a] = v[..., k]
    return m


def geometry(g, dg, ddg):
    """Own geometry at a point from the metric's first and second derivatives, dg[c,a,b] = d_c g_ab, ddg[c,d,a,b] = d_c d_d g_ab:
    g^ab, its derivatives, Gamma_dbc (first index lowered) and its derivatives, Gamma^a_bc and its derivatives."""
    gi, _ = inverse(g)
    dgi = -es("cam,mb->cab", es("am,cmn->can", gi, dg), gi)
    Gl = (es("bdc->dbc", dg) + es("cdb->dbc", dg) - dg) / 2
    dGl = (es("ebdc->edbc", ddg) + es("ecdb->edbc", ddg) - ddg) / 2
    G = es("ad,dbc->abc", gi, Gl)
    dG = es("ead,dbc->eabc", dgi, Gl) + es("ad,edbc->eabc", gi, dGl)
    return gi, dgi, Gl, dGl, G, dG


def riemann(G, dG):
    """R^a_bcd = d_c G^a_bd - d_d G^a_bc + G^a_ce G^e_bd - G^a_de G^e_bc"""
    return es("cabd->abcd", dG) - es("dabc->abcd", dG) + es("ace,ebd->abcd", G, G) - es("ade,ebc->abcd", G, G)


def text(x):
    return repr(float(x))


class File:
    """A data file: `point NAME key=value ...`, then lines `field numbers ...`."""

    def __init__(self, name, seed, head):
        self.path = os.path.join(OUT, name)
        self.lines = ["# " + l for l in head.strip().split("\n")]
        self.lines += ["# Made by tools/reference-points (seed %d, %d digits); do not edit by hand." % (seed, mp.mp.dps)]

    def point(self, name, **options):
        self.lines.append(" ".join(["point", name] + ["%s=%s" % (k, v if isinstance(v, str) else text(v)) for k, v in options.items()]))

    def put(self, field, values):
        self.lines.append(field + " " + " ".join(text(x) for x in np.asarray(values, dtype=object).ravel()))

    def close(self):
        os.makedirs(OUT, exist_ok=True)
        with open(self.path, "w") as f:
            f.write("\n".join(self.lines) + "\n")
        print("%s: %d bytes" % (os.path.normpath(self.path), os.path.getsize(self.path)))
