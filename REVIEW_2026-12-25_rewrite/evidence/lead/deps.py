#!/usr/bin/env python3
"""Module dependency matrix of the core crate: which top-level module names which other (non-test lines)."""
import re,sys,os,collections
root=sys.argv[1]
top=['spacetime','hydro','fields','mesh','initial_data','analysis','cce','run','error','convergence','prelude','lib']
def module(path):
    rel=os.path.relpath(path,root)
    p=rel.split(os.sep)
    return p[0].replace('.rs','')
edges=collections.Counter(); where=collections.defaultdict(list)
for d,_,fs in os.walk(root):
    for f in fs:
        if not f.endswith('.rs'): continue
        path=os.path.join(d,f)
        if 'test' in os.path.relpath(path,root): continue
        m=module(path)
        src=open(path).read()
        cut=src.find('#[cfg(test)]\nmod tests {')
        if cut>=0: src=src[:cut]
        for i,line in enumerate(src.split('\n'),1):
            code=line.split('//')[0]
            for t in re.findall(r'crate::(\w+)',code):
                if t in top and t!=m:
                    edges[(m,t)]+=1; where[(m,t)].append(f'{os.path.relpath(path,root)}:{i}')
mods=[t for t in top if t not in('lib',)]
print('from\\to'.ljust(14)+''.join(t[:9].rjust(10) for t in mods))
for a in top:
    print(a.ljust(14)+''.join((str(edges[(a,b)]) if edges[(a,b)] else '.').rjust(10) for b in mods))
want=sys.argv[2:] 
for w in want:
    a,b=w.split('>'); print(w); print('  '+'\n  '.join(where[(a,b)][:60]))
