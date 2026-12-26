# spin-weight -2 harmonics by the definition: sqrt((l-2)!/(l+2)!) ethbar ethbar Y_lm, 40 digits
import sys; sys.path.insert(0, "<SCRATCH>/areas/analysis/py")
import mpmath as mp
mp.mp.dps = 40
def P(l, m, x):  # associated Legendre with the Condon-Shortley phase, m >= 0
    p = mp.mpf(1)
    for k in range(m): p *= -(2*k+1) * mp.sqrt(1 - x*x)
    if l == m: return p
    q = x * (2*m+1) * p
    for n in range(m+2, l+1): p, q = q, (x*(2*n-1)*q - (n+m-1)*p) / (n-m)
    return q
def Y(l, m, th):
    a = abs(m); v = mp.sqrt((2*l+1)/(4*mp.pi) * mp.factorial(l-a)/mp.factorial(l+a)) * P(l, a, mp.cos(th))
    return v if m >= 0 else (-1)**a * v
def ybar2(l, m, th):  # ethbar eta = -(sin)^-s (d_th - (i/sin) d_ph)(sin^s eta); d_ph -> i m
    f0 = lambda t: Y(l, m, t)
    f1 = lambda t: -(mp.diff(f0, t) + m/mp.sin(t) * f0(t))
    g = lambda t: f1(t) / mp.sin(t)
    f2 = -mp.sin(th) * (mp.diff(g, th) + m/mp.sin(th) * g(th))
    return f2 * mp.sqrt(mp.factorial(l-2)/mp.factorial(l+2))
w = 0; n = 0
for line in open("<SCRATCH>/areas/analysis/ylm.txt"):
    th, ph, l, m, a, b = line.split(); l, m = int(l), int(m)
    v = ybar2(l, m, mp.mpf(th)) * mp.expj(m * mp.mpf(ph)); w = max(w, abs(v.real - mp.mpf(a)), abs(v.imag - mp.mpf(b))); n += 1
print(n, "values, l = 2..8, all m: largest difference", mp.nstr(w, 3))
