"""judge.py FOLDER: the criteria of PLAN.md."""
import csv, math, sys, os
d = sys.argv[1]; bad = 0
def mark(what, ok, text):
    global bad; bad += not ok; print(('met   ' if ok else 'MISSED'), what + ':', text)
def rows(name):
    return [[float(x) for x in l.split(',')] for l in open(os.path.join(d, name)) if l[0] in '0123456789-']
def at(r, T, c):
    b = [x for x in r if abs(x[0] - T) < 1e-6]; return b[0][c] if b else float('nan')
for s in ('z4c', 'ccz4'):
    for rho, ph, loss in ((1, 8.725451e-3, 1.225415e-3), (3, 1.077216e-4, 5.0637e-6)):
        r = rows(f'linear-wave_{rho}_{s}_0.4_1_0.2_1000_specified.csv'); p, l = -at(r, 1000, 1), -at(r, 1000, 2)
        l = abs(l)
        mark(f'linear wave {s} rho {rho} phase', abs(p - ph) <= .05 * ph + 5e-5, f'{p:.5g}, expected {ph:.5g}')
        mark(f'linear wave {s} rho {rho} loss', abs(l - loss) <= .05 * loss + 5e-5, f'{l:.5g}, expected {loss:.5g}')
P, L = {}, {}
for rho in (3, 5):
    r = rows(f'shifted-gauge-wave-0.01_{rho}_ccz4_1_1_0.25_1000_specified.csv'); P[rho] = abs(at(r, 900, 1)); lim = .125 * (2 / rho)**4
    mark(f'shifted wave rho {rho} reaches 1000', r[-1][0] >= 1000 - 1e-6 and all(map(math.isfinite, r[-1][:6])), f'last T = {r[-1][0]:g}')
    mark(f'shifted wave rho {rho} phase at 900', P[rho] <= lim, f'{P[rho]:.4g}, allowed {lim:.4g}')
    L[rho] = at(rows(f'shifted-gauge-wave-0.01_{rho}_z4c_1_1_0.25_10_specified.csv'), 10, 4)
for n, x in (('CCZ4 phase', P), ('Z4c g_xx at T = 10', L)):
    o = math.log(x[3] / x[5]) / math.log(5 / 3); mark(f'shifted wave, order, {n}', 3.5 <= o <= 4.5, f'{o:.3f}')
V, p_, RL, RS, VS, G = .6594983711, 1.590929128, 1.659435988, 3.75087199, .8247939491, 5 / 3
q = rows('shock.csv'); med = lambda x: (lambda y: .5 * (y[(len(y) - 1) // 2] + y[len(y) // 2]))(sorted(x))
cs = math.sqrt(G * p_ / (RL * (1 + G / (G - 1) * p_ / RL))); tail, contact, shock = .5 + .4 * (V - cs) / (1 - V * cs), .5 + .4 * V, .5 + .4 * VS; w = .25 * (shock - tail)
mid = [x for x in q if tail + w < x[0] < shock - w]; v, p = med([x[2] for x in mid]), med([x[3] for x in mid]); rho = max(x[1] for x in q if x[0] > tail)
z = sum(tail < x[0] < .5 * (contact + shock) and .1 < (x[1] - RL) / (RS - RL) < .9 for x in q)
mark('shock tube velocity', abs(v / V - 1) <= 1e-3, f'{v:.6f}, {100 * (v / V - 1):+.4f} %'); mark('shock tube pressure', abs(p / p_ - 1) <= 1e-3, f'{p:.6f}, {100 * (p / p_ - 1):+.4f} %')
mark('shock tube density', abs(rho / RS - 1) <= .05, f'{rho:.5f}, {100 * (rho / RS - 1):+.3f} %'); mark('shock tube contact', 1 <= z <= 14, f'{z} zones')
seen = 0
w0 = 2 * math.pi
for k in (10, 40):
    for name, c in (('C_y', k / 2), ('C_x', k / 2), ('C_t', k)):
        e = c * c - w0 * w0; want = (-c + math.sqrt(e), 0) if e > 0 else (-c, math.sqrt(-e))
        f = [(float(l[4]), abs(float(l[5]))) for l in csv.reader(open(os.path.join(d, 'damping.csv'))) if l and l[0] == str(k) and l[3] == name]
        s = min(f, key=lambda x: math.hypot(x[0] - want[0], x[1] - want[1]))
        ok = abs(s[0] / want[0] - 1) <= .01 and (abs(s[1] / want[1] - 1) <= .01 if want[1] else s[1] <= .01 * abs(want[0]))
        mark(f'damping kappa {k} {name}', ok, f'{s[0]:.6f} {s[1]:.6f}, exact {want[0]:.6f} {want[1]:.6f}')
print('missed:', bad)
