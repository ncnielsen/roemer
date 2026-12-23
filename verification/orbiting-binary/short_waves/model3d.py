"""The linearised Z4c system on a slab of refined grid: 22 fields, one refined box between two faces (x), plane waves (ky, kz) along them; stencils from the program (`z4c_grid_symbol` at h = 1 and 2),
steps, band, injection as in model1d.py. The eigenvalues of one parent step give the growth rate of every mode.
python model3d.py STENCIL_H1 STENCIL_H2 N0 N1 TIME_ORDER ky,kz [ky,kz ...]"""
import sys, numpy as np, scipy.linalg as sl
F = 22; C = .25
def load(p): a = np.loadtxt(p); return a[:, :3], a[:, 3].astype(int), a[:, 4].astype(int), a[:, 5]
def operator(st, h, n, k, outer):
    """S(x − y) displaces y, answers at x: (L u)_i = Σ_d S(d) u_{i−d}, with e^{i k·x} along y and z."""
    x, r, c, v = st; B = {}
    for d in range(-3, 4):
        m = x[:, 0] == d; M = np.zeros((F, F), complex); np.add.at(M, (r[m], c[m]), v[m] * np.exp(-1j * h * (x[m, 1] * k[0] + x[m, 2] * k[1]))); B[d] = M
    A = np.zeros((n * F, n * F), complex)
    for i in range(3, n - 3):
        for d, M in B.items(): A[i * F:(i + 1) * F, (i - d) * F:(i - d + 1) * F] = M
    if outer:                                       # u_t = −s (∂_n u + u/r), speed √2 for the lapse
        s = np.ones(F); s[18] = np.sqrt(2)
        for i in list(range(3)) + list(range(n - 3, n)):
            X = (i - (n - 1) / 2) * h; j = np.arange(5) + min(max(i - 2, 0), n - 5)
            w = np.linalg.solve(np.vander((j - i) * h, 5, increasing=True).T, np.eye(5)[1])
            for a, q in zip(j, w): A[i * F:(i + 1) * F, a * F:(a + 1) * F] -= np.diag(s * np.sign(X) * q)
            A[i * F:(i + 1) * F, i * F:(i + 1) * F] -= np.diag(s / abs(X))
    return A
def step(s1, s2, n0, n1, k, order=2, sub=2):
    h0, h1 = 2., 1.; dt = C * h0; N0, N1 = n0 * F, n1 * F; A0, A1 = operator(s2, h0, n0, k, True), operator(s1, h1, n1, k, False)
    band = [i for i in range(n1) if i < 3 or i >= n1 - 3]; P = np.zeros((n1, n0))
    tr = [sum(w * np.exp(1j * q * h0 * o) for w, o in zip((-1 / 16, 9 / 16, 9 / 16, -1 / 16), (-1.5, -.5, .5, 1.5))) for q in k]   # interpolation halfway, along the face
    f = np.real(np.prod([(1 + t) / 2 for t in tr]))   # its mean over coincident and halfway points
    for i in band:
        q = (i - (n1 - 1) / 2) * h1 / h0 + (n0 - 1) / 2; b = int(np.floor(q)); q -= b
        P[i, b - 1:b + 3] = np.array([-q * (q - 1) * (q - 2) / 6, (q + 1) * (q - 1) * (q - 2) / 2, -(q + 1) * q * (q - 2) / 2, (q + 1) * q * (q - 1) / 6]) * f
    P = np.kron(P, np.eye(F)); keep = np.ones(N1); [keep.__setitem__(slice(i * F, (i + 1) * F), 0) for i in band]; keep = keep[:, None]
    T = N0 + N1 + N0; I = np.eye(T, dtype=complex); u0, u1, uo = I[:N0], I[N0:N0 + N1], I[N0 + N1:]
    def rk4(A, y, dt, fill):
        k1 = A @ y; k2 = A @ fill(y + dt / 2 * k1, .5); k3 = A @ fill(y + dt / 2 * k2, .5); k4 = A @ fill(y + dt * k3, 1.); return fill(y + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4), 1.)
    new = rk4(A0, u0, dt, lambda y, f: y); y = u1; Bo, B0, Bn = P @ uo, P @ u0, P @ new
    for half in range(sub):
        def fill(y, f):
            s = (half + f) / sub
            return keep * y + ((.5 * s * (s - 1) * Bo + (1 - s * s) * B0 + .5 * s * (s + 1) * Bn) if order == 2 else ((1 - s) * B0 + s * Bn))
        y = rk4(A1, y, dt / sub, fill)
    out = new.copy(); off = (n0 - 1) // 2 - (n1 - 1) // 4
    for c in range(6, n1 - 6, 2): out[(off + c // 2) * F:(off + c // 2 + 1) * F] = y[c * F:(c + 1) * F]
    return np.vstack([out, y, u0]), dt
if __name__ == '__main__':
    s1, s2 = load(sys.argv[1]), load(sys.argv[2]); n0, n1, order = map(int, sys.argv[3:6])
    for a in sys.argv[6:]:
        k = [float(v) for v in a.split(',')]; M, dt = step(s1, s2, n0, n1, k, order); l = sl.eigvals(M); l = l[abs(l) > .3]
        g, o = np.log(abs(l)) / dt, np.angle(l) / dt; j = np.argsort(-g); j = [i for i in j if abs(o[i]) > .5][:6]
        print('k', a, 'fastest growing with |ω| > 0.5 (ω: rate)', ' '.join('%.3f:%+.4f' % (o[i], g[i]) for i in j), '| any ω: %+.4f' % g.max(), flush=True)
