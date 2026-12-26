"""Reference values for what is computed from gravitational waves: the spin-weighted harmonics, the radiated energy and angular momentum of
wave packets, and the spectrum of a periodic box.

Harmonics: -2Y_lm by applying the lowering operator twice to Y_lm (an associated Legendre function), by its definition with derivatives.
Radiation: h_lm = A exp(-i w t) exp(-t^2 / 2 s^2), h = h+ - i hx = sum h_lm(t - r) -2Y_lm / r. The flux of energy is
(1/16 pi) sum |d_t h_lm|^2, and a pattern that turns with angular velocity w/m in the direction of phi carries J = (m/w) E: the angular
momentum is (1/16 pi) sum m Im(h conj(d_t h)). Both integrals of the Gaussian packet are done by hand.
Spectrum: the waves' energy density is <d_t h_ij d_t h_ij>/(32 pi) and the critical one 3 H^2/(8 pi), so Omega = <d_t h_ij^2>/(12 H^2); the
sum over the box's modes as an integral over ln k gives Omega(k) of a shell. The two polarisations are found from a pair of unit vectors
across k; k in this projection is the symbol of the fourth-order centred difference, as the papers define it."""
import itertools
from common import *

SEED = 20261232
L_MAX = 4


def ylm(l, m, theta):
    """Y_lm at phi = 0 (Condon-Shortley phase)."""
    a = abs(m)
    x = lambda t: mp.cos(t)
    # P_l^a(x) = (-1)^a (1-x^2)^(a/2) d^a/dx^a P_l(x), and P_l(x) by its sum
    c = [mp.mpf(0)] * (l + 1)
    for k in range(l // 2 + 1):
        c[l - 2 * k] = mp.mpf((-1) ** k) * mp.binomial(l, k) * mp.binomial(2 * l - 2 * k, l) / 2 ** l
    for _ in range(a):
        c = [j * c[j] for j in range(1, len(c))]
    p = (-1) ** a * mp.sin(theta) ** a * sum(v * x(theta) ** j for j, v in enumerate(c))
    y = mp.sqrt(mp.mpf(2 * l + 1) / (4 * mp.pi) * mp.factorial(l - a) / mp.factorial(l + a)) * p
    return y if m >= 0 else (-1) ** a * y


def spin2(l, m, theta):
    """-2Y_lm at phi = 0: the lowering operator on spin s is -(sin)^-s (d_theta - i/sin d_phi) (sin)^s, and gives
    -sqrt((l+s)(l-s+1)) times the harmonic of spin s - 1."""
    y1 = lambda t: (mp.diff(lambda u: ylm(l, m, u), t) + m / mp.sin(t) * ylm(l, m, t)) / mp.sqrt(l * (l + 1))
    inner = lambda t: y1(t) / mp.sin(t)
    return mp.sin(theta) * (mp.diff(inner, theta) + m / mp.sin(theta) * inner(theta)) / mp.sqrt((l - 1) * (l + 2))


def main():
    rng = Random(SEED)
    out = File("waves.txt", SEED, """What is computed from waves.
harmonics: -2Y_lm, l = 2 to 4, m = -l to l, real and imaginary part.
radiation: h_lm = amplitude exp(-i omega t) exp(-t^2 / 2 width^2); modes: l, m, amplitude, omega, width; energy; angular_momentum (z).
spectrum: D_ij = sum C_ij cos(2 pi n.x / length + phase) on points^3 points; modes: n (3), phase, C_ij (6); omega: shells 1, 2, ...""")
    modes = [(l, m) for l in range(2, L_MAX + 1) for m in range(-l, l + 1)]
    for _ in range(6):
        t, p = rng.uniform(0.2, 2.9), rng.uniform(-3, 3)
        out.point("harmonics", theta=t, phi=p)
        v = []
        for l, m in modes:
            y = spin2(l, m, mp.mpf(t))
            v += [y * mp.cos(m * mp.mpf(p)), y * mp.sin(m * mp.mpf(p))]
        out.put("values", v)
    for n in range(8):
        out.point("radiation")
        some = rng.sample(modes, 1 if n < 4 else 4)
        e, j, rows = mp.mpf(0), mp.mpf(0), []
        for l, m in some:
            a, w, s = rng.uniform(0.2, 1), rng.choice([-1, 1]) * rng.uniform(0.8, 1.5), rng.uniform(8, 12)
            rows += [l, m, a, w, s]
            a, w, s = map(mp.mpf, (a, w, s))
            e += a ** 2 * (w ** 2 * s + 1 / (2 * s)) * mp.sqrt(mp.pi) / (16 * mp.pi)
            j += m * a ** 2 * w * s * mp.sqrt(mp.pi) / (16 * mp.pi)
        out.put("modes", rows)
        out.put("energy", [e])
        out.put("angular_momentum", [j])
    N = 12
    for _ in range(4):
        length, hubble = rng.uniform(1, 7), rng.uniform(0.3, 2)
        shells = {b: [] for b in range(1, N // 2)}
        for n in itertools.product(range(-N // 2, N // 2), repeat=3):
            b = int(mp.nint(mp.sqrt(sum(c * c for c in n))))
            if b in shells:
                shells[b].append(n)
        power = {b: mp.mpf(0) for b in shells}
        rows = []
        for b in shells:
            n = rng.choice(shells[b])
            C = rng.nor(1.0, (6,))
            rows += list(n) + [rng.uniform(-3, 3)] + list(C)
            dx = mp.mpf(length) / N
            k = np.array([(8 * mp.sin(2 * mp.pi * c / N) - mp.sin(4 * mp.pi * c / N)) / (6 * dx) for c in n], dtype=object)
            axis = big(np.eye(3)[int(np.argmin(np.abs(np.array(n))))])
            u = np.cross(k, axis)
            u = u / mp.sqrt(u @ u)
            v = np.cross(k, u)
            v = v / mp.sqrt(v @ v)
            C = full3(big(C))
            plus, cross = (u @ C @ u - v @ C @ v) / 2, u @ C @ v
            # <D_ij D_ij> of the wave; two of the shell's modes, n and -n, carry it
            power[b] += (2 * plus ** 2 + 2 * cross ** 2) / 2
        out.point("spectrum", points=str(N), length=length, hubble=hubble)
        out.put("modes", rows)
        omega = []
        for b, all_modes in shells.items():
            k1 = 2 * mp.pi / mp.mpf(length)
            # modes per unit of ln k at the shell's radius, times the mean per mode
            density = 4 * mp.pi * (b * k1) ** 3 / k1 ** 3
            omega.append(power[b] / (12 * mp.mpf(hubble) ** 2) * density / len(all_modes))
        out.put("omega", omega)
    out.close()


if __name__ == "__main__":
    main()
