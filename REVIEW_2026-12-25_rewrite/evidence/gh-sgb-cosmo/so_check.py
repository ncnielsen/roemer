# own solution of the second-order problem for two crossed plane waves: mode ODEs with scipy, TT amplitude at K = k1 + k2
import numpy as np, sys
from scipy.integrate import solve_ivp
c1, c2, ph2 = 0.03 * 2 / 3, 0.02 * 2 / 3, 0.4; k1 = np.array([1., 0, 0]); k2 = np.array([0, 2., 0]); K = k1 + k2; t0 = 0.5
K2 = K @ K
def rhs(t, y):
    H = 1 / t; out = np.zeros(4 + 18)
    f1, d1, f2, d2 = y[:4]
    out[0] = d1; out[1] = -4 * H * d1 - f1 * (k1 @ k1) / 3; out[2] = d2; out[3] = -4 * H * d2 - f2 * (k2 @ k2) / 3
    p1 = d1 / H + f1; p2 = d2 / H + f2
    # Phi = f1 cos A + f2 cos B; A = k1.x, B = k2.x + 0.4. Coefficient of cos(A + B) in Sigma_ij
    S = 2 * f1 * f2 * (np.outer(k1, k1) + np.outer(k2, k2))          # -4 Phi dd Phi : +4 f1 f2 cosA cosB (k1k1 + k2k2) -> 1/2
    S = S + f1 * f2 * (np.outer(k1, k2) + np.outer(k2, k1))          # -2 dPhi dPhi : -2 f1 f2 sinA sinB (..) -> +1/2 * 2
    S = S - 0.5 * p1 * p2 * (np.outer(k1, k2) + np.outer(k2, k1))    # + dpsi dpsi / H^2
    h = y[4:13].reshape(3, 3); hd = y[13:22].reshape(3, 3)
    out[4:13] = hd.ravel(); out[13:22] = (-2 * H * hd - K2 * h + 2 * S).ravel()
    return out
y0 = np.zeros(22); y0[0] = c1; y0[2] = c2
sol = solve_ivp(rhs, (t0, 8.0), y0, rtol=1e-12, atol=1e-16, t_eval=[1, 2, 4, 8], method='DOP853')
e1 = np.array([K[1], -K[0], 0]) / np.sqrt(K2); e2 = np.array([0, 0, 1.])
tt = lambda M: (e1 @ M @ e1 - e2 @ M @ e2) / 2
ref = {t: (tt(sol.y[4:13, i].reshape(3, 3)), tt(sol.y[13:22, i].reshape(3, 3)), sol.y[4:13, i].reshape(3, 3)) for i, t in enumerate(sol.t)}
idx = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)]
err = {}
for L in open(sys.argv[1]):
    v = L.split(); n = int(v[0]); t = float(v[1]); c = np.array([float(x) for x in v[2:]]).reshape(12, 2)
    # cos(A + B) = cos(K.x + 0.4) = cos 0.4 cos Kx - sin 0.4 sin Kx
    amp = c @ np.array([np.cos(ph2), -np.sin(ph2)]); off = c @ np.array([np.sin(ph2), np.cos(ph2)])
    M = np.zeros((3, 3)); D = np.zeros((3, 3))
    for q, (i, j) in enumerate(idx): M[i, j] = M[j, i] = amp[q]; D[i, j] = D[j, i] = amp[6 + q]
    r = ref[t]; scale = max(abs(r[0]) * np.sqrt(K2), abs(r[1]))
    e = (tt(M) - r[0]) * np.sqrt(K2) / scale, (tt(D) - r[1]) / scale, np.abs(M - r[2]).max() / np.abs(r[2]).max()
    err.setdefault(t, []).append((n, max(abs(e[0]), abs(e[1])), e[2], np.abs(off).max() / np.abs(amp).max()))
for t in err:
    s = '  '.join('N=%d: TT %.2e, all h_ij %.2e, wrong phase %.0e' % e for e in err[t])
    o = [np.log(a[1] / b[1]) / np.log(b[0] / a[0]) for a, b in zip(err[t], err[t][1:])]
    print('tau = %g: h_TT(own) = %+.6e  relative errors %s  orders %s' % (t, ref[t][0], s, ' '.join('%.2f' % x for x in o)))
