"""Slow growth in the shell runs: RMS energy error per swing (21M), and the growing part a that its change could hide.
Usage: python3 tools/shell_growth.py file.csv ...   A growing part uncorrelated with the steady error E adds as sqrt(E^2 + a^2)."""
import math, sys
P = 21.0
for f in sys.argv[1:]:
    d = [tuple(map(float, l.split(',')[:2])) for l in open(f) if l[0].isdigit()]
    m, t = [], d[-1][0]
    while t - P >= 40:  # the first 40M hold the start-up
        w = [e * e for x, e in d if t - P < x <= t]
        m.append((t, sum(w) / len(w)))
        t -= P
    m = m[::-1]
    base = min(e2 for _, e2 in m)
    print(f.split('/')[-1], 'RMS per swing:', ' '.join(f'{x:.0f}M:{math.sqrt(e2):.6e}' for x, e2 in m))
    a = [(x, math.sqrt(max(e2 - base, 0))) for x, e2 in m]
    print('   part above the lowest swing:', ' '.join(f'{v:.1e}' for _, v in a))
    k = [math.log(b[1] / c[1]) / (b[0] - c[0]) for c, b in zip(a[-4:], a[-3:]) if c[1] > 0 and b[1] > 0]
    print('   rate per M over the last swings:', ' '.join(f'{v:.4f}' for v in k))
