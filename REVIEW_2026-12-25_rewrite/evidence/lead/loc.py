import re,os,sys
W='<REPO>'
def nontest(s):
    m=re.search(r'\n[ \t]*#\[cfg\((?:all\()?test[^\]]*\]\s*\n(?:[ \t]*#\[[^\]]*\]\s*\n)*[ \t]*(?:pub(?:\([a-z]+\))? )?mod \w+ \{',s)
    return s[:m.start()] if m else s
def loc(p):
    s=open(p,errors='replace').read()
    if p.endswith('.rs'): s=nontest(s)
    s=re.sub(r'/\*.*?\*/','',s,flags=re.S)
    return sum(1 for l in s.split('\n') if l.strip() and not l.strip().startswith('//'))
if __name__=='__main__':
    tot={}
    rows=[]
    for root in sys.argv[1:]:
        for d,_,fs in os.walk(os.path.join(W,root)):
            for f in fs:
                p=os.path.join(d,f)
                if not f.endswith(('.rs','.cu')): continue
                rel=os.path.relpath(p,W)
                t=bool(re.search(r'test|/examples/|/benches/|emag_diagnosis|magnetised_star|every_key|cosmology/convergence',rel))
                n=loc(p); rows.append((n,t,rel)); k=(root,'test' if t else 'code'); tot[k]=tot.get(k,0)+n
    for n,t,rel in sorted(rows,reverse=True):
        if not t: print(n,rel)
    print(tot)
