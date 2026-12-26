"""Where a run spends its time. usage: show.py PROGRAM X.prof [rows]   (self: the innermost function of the program itself; total: anywhere on the stack)"""
import bisect, collections, re, subprocess, sys
prog, prof, rows = sys.argv[1], sys.argv[2], int(sys.argv[3]) if len(sys.argv) > 3 else 25
sym = []
for l in subprocess.run(['nm', '-n', '-C', '--defined-only', prog], capture_output=True, text=True).stdout.splitlines():
    a, k, name = l.split(' ', 2)
    if k.lower() in 'tw': sym.append((int(a, 16), re.sub(r'::h[0-9a-f]{16}$', '', name)))
at = [a for a, _ in sym]
def name(x):
    i = bisect.bisect_right(at, x) - 1
    return sym[i][1] if 0 <= i and x - at[i] < 1 << 20 else '?'
me, tot, N = collections.Counter(), collections.Counter(), 0
for l in open(prof):
    f = [name(int(x, 16)) for x in l.split()[2:]]   # the first two are the handler and the signal frame
    if not f: continue
    N += 1; me[next((g for g in f if g != '?'), '?')] += 1
    for g in set(f): tot[g] += 1
print(N, 'samples')
print('self'); [print(f'{100*c/N:6.1f} %  {g[:150]}') for g, c in me.most_common(rows)]
print('total'); [print(f'{100*c/N:6.1f} %  {g[:150]}') for g, c in tot.most_common(rows * 2)]
