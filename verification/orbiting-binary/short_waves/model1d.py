"""One-dimensional model of the refined grid: the wave equation u_t = v, v_t = u_xx with the program's stencils (fourth order, dissipation, RK4 at Courant
0.25, a child box of half the spacing with two steps per parent step, its three-point band by cubic interpolation in space and quadratic in time from
the parent's older, old and new states, injection back, a Sommerfeld band outside). The map of one parent step is a matrix; its eigenvalues give every mode's frequency and lifetime
with no run at all. python model1d.py [ky]: ky is a wavenumber along the face, or two joined by a comma (their terms from each level's own symbol)."""
import sys, numpy as np
C = .25
def level(n, h, eps, ky, outer, speed=1.):
    A = np.zeros((2 * n, 2 * n)); I = np.arange(3, n - 3)
    q = np.atleast_1d(ky) * h; k2 = ((30 - 32 * np.cos(q) + 2 * np.cos(2 * q)) / 12).sum() / h ** 2; ko = eps / h * (np.sin(q / 2) ** 6).sum()
    for i in I:
        A[i, n + i] += 1
        for d, w in zip(range(-2, 3), (-1, 16, -30, 16, -1)): A[n + i, i + d] += speed ** 2 * w / 12 / h ** 2
        A[n + i, i] -= speed ** 2 * k2
        for o in (0, n):
            for d, w in zip(range(-3, 4), (1, -6, 15, -20, 15, -6, 1)): A[o + i, o + i + d] += eps * w / 64 / h
            A[o + i, o + i] -= ko
    if outer:                                       # u_t = ∓u_x − u/r with fourth-order differences, one-sided at the edge
        for i in list(range(3)) + list(range(n - 3, n)):
            x = (i - (n - 1) / 2) * h; s = np.sign(x)
            j = np.arange(5) + min(max(i - 2, 0), n - 5)
            w = np.linalg.solve(np.vander((j - i) * h, 5, increasing=True).T, np.eye(5)[1])
            for o in (0, n): A[o + i, o + j] -= speed * s * w; A[o + i, o + i] -= speed / abs(x)
    return A
def step_matrix(h0, n0, n1, eps0, eps1, ky=0., order=2, speed=1.):
    """The map (parent, child, parent's older) → the same after one parent step."""
    N0, N1 = 2 * n0, 2 * n1; h1 = h0 / 2; dt = C * h0
    A0, A1 = level(n0, h0, eps0, ky, True, speed), level(n1, h1, eps1, ky, False, speed)
    band = [i for i in range(n1) if i < 3 or i >= n1 - 3]
    B = np.zeros((N1, N0))                          # prolongation to the band
    for i in band:
        s = (i - (n1 - 1) / 2) * h1 / h0 + (n0 - 1) / 2; b = int(np.floor(s)); q = s - b
        w = [-q * (q - 1) * (q - 2) / 6, (q + 1) * (q - 1) * (q - 2) / 2, -(q + 1) * q * (q - 2) / 2, (q + 1) * q * (q - 1) / 6]
        for o0, o1 in ((0, 0), (n0, n1)): B[o1 + i, o0 + b - 1:o0 + b + 3] = w
    keep = np.ones(N1); keep[[o + i for o in (0, n1) for i in band]] = 0; K = np.diag(keep)
    T = N0 + N1 + N0; id = np.eye(T); u0, u1, uo = id[:N0], id[N0:N0 + N1], id[N0 + N1:]
    def rk4(A, y, dt, fill):
        k1 = A @ y; k2 = A @ fill(y + dt / 2 * k1, .5); k3 = A @ fill(y + dt / 2 * k2, .5); k4 = A @ fill(y + dt * k3, 1.)
        return fill(y + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4), 1.)
    new = rk4(A0, u0, dt, lambda y, f: y); y = u1
    for half in range(2):
        def fill(y, f):
            s = .5 * half + .5 * f
            p = (.5 * s * (s - 1) * uo + (1 - s * s) * u0 + .5 * s * (s + 1) * new) if order == 2 else (1 - s) * u0 + s * new
            return K @ y + B @ p
        y = rk4(A1, y, dt / 2, fill)
    out = new.copy(); off = (n0 - 1) // 2 - (n1 - 1) // 4
    for c in range(6, n1 - 6, 2):                   # injection
        for o0, o1 in ((0, 0), (n0, n1)): out[o0 + off + c // 2] = y[o1 + c]
    return np.vstack([out, y, u0]), dt
def modes(*a, **k):
    M, dt = step_matrix(*a, **k); l = np.linalg.eigvals(M); l = l[abs(l) > 1e-6]
    return abs(np.angle(l)) / dt, np.log(abs(l)) / dt
if __name__ == '__main__':
    kys = [[float(w) for w in v.split(',')] for v in sys.argv[1:]] or [0.]
    for ky in kys:
        lo = max(.8, np.sqrt(sum(k * k for k in np.atleast_1d(ky))))
        for name, a in (('base h0=2 ±80, ±40', (2., 81, 81, .1, .1)), ('eps 0.5', (2., 81, 81, .5, .5)), ('eps 0.5 on level 1', (2., 81, 81, .1, .5)), ('no dissipation', (2., 81, 81, 0., 0.)),
                        ('flat f1 ±40, ±20', (2., 41, 41, .1, .1)), ('h0=1.5', (1.5, 109, 109, .1, .1))):
            om, g = modes(*a, ky=ky); print('ky', ky, name, '| longest-lived with ω > %.2f (ω: rate)' % lo + ':', ' '.join('%.3f:%.4f' % (om[i], g[i]) for i in np.argsort(-g) if om[i] > lo and om[i] < 4)[:90])
