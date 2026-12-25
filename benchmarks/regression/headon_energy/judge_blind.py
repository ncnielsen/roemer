"""The blind check of README.md: python3 judge_blind.py predict OLD.h5   and then   python3 judge_blind.py judge OLD.h5 NEW.h5
E_rad is the time integral of |integral of psi4 dt|^2, so the change of psi4 by 1/g_tt(t) belongs inside the inner integral."""
import sys, h5py, numpy as np
def read(f):
    h = h5py.File(f); p = h['psi4']; w = h[[k for k in h if 'cce' in k][0]]; c = lambda k: w[k + '_re'][:]
    trace = (c('gxx_l0m0') + c('gyy_l0m0') + c('gzz_l0m0')) / np.sqrt(4 * np.pi)
    part = (c('gzz_l2m0') - (c('gxx_l2m0') + c('gyy_l2m0')) / 2) / np.sqrt(4 * np.pi / 5)
    t = p['t'][:]
    return t, p['abs_psi4_20'][:], p['E_rad'][:], np.interp(t, w['t'][:], (trace - part) / 3), h
def signed(a):  # psi4_20 is real; it changes sign at every inner minimum below half of both neighbours
    s = np.ones(len(a))
    for i in range(1, len(a) - 1):
        if a[i] < 0.5 * min(a[i - 1], a[i + 1]): s[i:] *= -1
    return a * s
def energy(t, s):
    cum = lambda y: np.concatenate([[0], np.cumsum((y[1:] + y[:-1]) / 2 * np.diff(t))])
    return cum(cum(s) ** 2)[-1]
t, a, E, g, h = read(sys.argv[2]); s = signed(a); P = E[-1] * energy(t, s / g) / energy(t, s)
print('sign changes', int((np.diff(np.sign(s)) != 0).sum()), ' old E_rad', E[-1], ' predicted', P, ' ratio', P / E[-1])
if sys.argv[1] == 'judge':
    _, _, En, _, n = read(sys.argv[3])
    same = all(len(h[k][x]) == len(n[k][x]) and np.array_equal(h[k][x][:], n[k][x][:], equal_nan=True) for k in ('track', 'horizon') for x in h[k])
    d = P / En[-1] - 1
    print('new E_rad', En[-1], ' apart %.3f %%' % (100 * d), ' spacetime unchanged:', same)
    print('CONFIRMED' if abs(d) < 0.01 and same else 'NOT CONFIRMED')
