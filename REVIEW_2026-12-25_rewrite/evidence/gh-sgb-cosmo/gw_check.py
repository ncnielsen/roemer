# own Omega_GW(k): from the definition rho_GW = <h'_ij h'_ij>/(32 pi), rho_c = 3H^2/(8 pi); the projector built from an orthonormal basis, not from P P - PP/2
import numpy as np, sys
for fn in sys.argv[1:]:
    L = open(fn).read().split('\n'); n, l, hub = L[0].split(); n = int(n); l = float(l); hub = float(hub)
    d = np.array([[float(x) for x in s.split()] for s in L[1:1 + n**3]]).reshape(n, n, n, 6)
    bins = [tuple(float(x) for x in s.split()) for s in L[1 + n**3:] if s.strip()]
    T = np.zeros((n, n, n, 3, 3)); idx = [[0, 1, 2], [1, 3, 4], [2, 4, 5]]
    for i in range(3):
        for j in range(3): T[..., i, j] = d[..., idx[i][j]]
    F = np.fft.fftn(T, axes=(0, 1, 2)) / n**3        # Fourier series coefficients: T = sum F e^{ikx}
    m = np.array([i if i < (n + 1) // 2 else i - n for i in range(n)]); h = l / n
    k = 2 * np.pi / l * m; kl = (8 * np.sin(k * h) - np.sin(2 * k * h)) / (6 * h)
    # power per mode |T^TT_ij|^2 through two polarisation tensors
    P = np.zeros((n, n, n)); R = np.zeros((n, n, n)); odd = np.zeros((n, n, n), bool)
    for a in range(n):
        for b in range(n):
            for c in range(n):
                R[a, b, c] = np.sqrt(m[a]**2 + m[b]**2 + m[c]**2)
                q = np.array([kl[a], kl[b], kl[c]]); nq = np.linalg.norm(q)
                if nq < 1e-12: continue
                q /= nq; t = np.array([1., 0, 0]) if abs(q[0]) < 0.6 else np.array([0, 1., 0])
                e1 = np.cross(q, t); e1 /= np.linalg.norm(e1); e2 = np.cross(q, e1)
                M = F[a, b, c]; plus = (e1 @ M @ e1 - e2 @ M @ e2) / np.sqrt(2); cross = (e1 @ M @ e2 + e2 @ M @ e1) / np.sqrt(2)
                P[a, b, c] = abs(plus)**2 + abs(cross)**2; odd[a, b, c] = (n % 2 == 0) and (-n // 2 in (m[a], m[b], m[c]))
    print(fn, 'n =', n, ' bin: ratio of the code to dOmega/dlnk = 4 pi m^3 <|h\'_TT|^2>_shell/(12 H^2):')
    out = []
    for (kb, om, cnt) in bins:
        s = np.rint(R) == round(kb * l / 2 / np.pi)
        # number of modes per ln k in the continuum: 4 pi m^3
        mm = round(kb * l / 2 / np.pi); own = 4 * np.pi * mm**3 * P[s].mean() / (12 * hub**2)
        out.append((mm, om / own - 1, int(cnt), int(s.sum()), int(odd[s].sum())))
    print('   ', ' '.join('m=%d: %+.1e (%d/%d modes, %d with a Nyquist index)' % o for o in out))
