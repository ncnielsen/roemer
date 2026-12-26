"""Double-precision instructions per kernel from the counts of a run:  table.py COUNTS [FIRST LAST]   (lines of the file; a division counts 8, a square root 8)"""
import sys
K = ['dadd', 'dmul', 'ddiv', 'dsqrt', 'dcmp', 'dfma', 'gload', 'gstore', 'lload', 'lstore', 'int', 'branch']
rows = [l.split() for l in open(sys.argv[1])]
a, b = (int(x) for x in sys.argv[2:4]) if len(sys.argv) > 3 else (0, len(rows))
T = {}
for r in rows[a:b]:
    t = T.setdefault(r[0], [0] * (2 + len(K)))
    for i, x in enumerate(r[1:]): t[i] += int(x)
cost = {k: v[2] + v[3] + 8 * v[4] + 8 * v[5] + v[6] + v[7] for k, v in T.items()}
total = sum(cost.values()) or 1
print(f"{'kernel':22s} {'launches':>8s} {'threads':>10s} {'double instr.':>14s} {'share':>7s} {'per thread':>10s} {'divisions':>11s} {'loads':>13s}")
for k in sorted(T, key=lambda k: -cost[k]):
    v = T[k]; print(f"{k:22s} {v[0]:8d} {v[1]:10d} {cost[k]:14d} {100 * cost[k] / total:6.1f}% {cost[k] / max(v[1], 1):10.1f} {v[4]:11d} {v[8]:13d}")
