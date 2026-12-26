#!/usr/bin/env python3
"""Repeated code by token k-grams. Two modes: exact (identifiers kept) and renamed (identifiers -> I, numbers -> N).
Test code is left out (files with 'test' in the path, and everything after `#[cfg(test)] mod ... {` in a file)."""
import re,sys,os,collections
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import nontest
roots=sys.argv[3:]; k=int(sys.argv[1]); mode=sys.argv[2]
tok=re.compile(r'''//[^\n]*|/\*.*?\*/|r#".*?"#|"(?:\\.|[^"\\])*"|'(?:\\.|[^'\\])'|[A-Za-z_]\w*|\d[\w.]*|\n|[^\sA-Za-z_0-9]''',re.S)
KW=set('fn let mut for in if else match return pub struct impl use mod as ref move while loop break continue const static true false Some None Ok Err self Self where unsafe dyn trait enum type int double void __global__ __device__ inline'.split())
files={}
for root in roots:
    for d,_,fs in os.walk(root):
        for f in fs:
            p=os.path.join(d,f)
            if not (f.endswith('.rs') or f.endswith('.cu')): continue
            if re.search(r'test|/examples/|/benches/',p): continue
            s=open(p).read()
            if p.endswith('.rs'): s=nontest.strip(s)
            line=1; out=[]
            for t in tok.finditer(s):
                x=t.group(0)
                if x=='\n': line+=1; continue
                if x.startswith('//') or x.startswith('/*'): line+=x.count('\n'); continue
                l=line; line+=x.count('\n')
                if mode=='renamed':
                    if re.match(r'[A-Za-z_]',x) and x not in KW: x='I'
                    elif x[0].isdigit(): x='N'
                    elif x[0]=='"': x='S'
                out.append((x,l))
            files[p]=out
idx=collections.defaultdict(list)
for p,ts in files.items():
    xs=[t[0] for t in ts]
    for i in range(0,len(xs)-k+1):
        idx[hash(tuple(xs[i:i+k]))].append((p,i))
cov=collections.defaultdict(set); pairs=collections.Counter(); pl=collections.defaultdict(set)
for h,occ in idx.items():
    if len(occ)<2: continue
    seen=[]
    for p,i in occ:
        # overlapping self-matches (tables of the same shape) are not clones
        if any(p==q and abs(i-j)<k for q,j in seen): continue
        seen.append((p,i))
    if len(seen)<2 or len(seen)>40: continue
    for p,i in seen:
        ls=set(l for _,l in files[p][i:i+k]); cov[p]|=ls
    ps=sorted(set(p for p,_ in seen))
    for a in range(len(ps)):
        for b in range(a+1,len(ps)):
            for p,i in seen:
                if p==ps[a]: pl[(ps[a],ps[b])]|=set(l for _,l in files[p][i:i+k])
    c=collections.Counter(p for p,_ in seen)
    for p,n in c.items():
        if n>1:
            for q,i in seen:
                if q==p: pl[(p,p)]|=set(l for _,l in files[p][i:i+k])
codelines={p:len(set(l for _,l in ts)) for p,ts in files.items()}
tot=sum(codelines.values()); dup=sum(len(v) for v in cov.values())
print(f'mode {mode}, k = {k} tokens: {tot} code lines in {len(files)} files, {dup} lines ({100*dup/tot:.1f} %) lie in a repeated run')
base=os.path.commonpath(roots) if len(roots)>1 else roots[0]
print('files with most repeated lines')
for p,v in sorted(cov.items(),key=lambda x:-len(x[1]))[:22]: print(f'  {len(v):5d} of {codelines[p]:5d} ({100*len(v)//codelines[p]:3d} %)  {os.path.relpath(p,base)}')
print('pairs (lines of the first file)')
for (a,b),v in sorted(pl.items(),key=lambda x:-len(x[1]))[:40]: print(f'  {len(v):5d}  {os.path.relpath(a,base)}  ~  {os.path.relpath(b,base)}')
