import re
S='<SCRATCH>'; W=S+'/work/roemer/'; t=open(S+'/areas/tools/report.in').read(); bad=[]; out=''; i=0
def line(p,pat):
    for n,l in enumerate(open(W+p,encoding='utf-8',errors='replace'),1):
        if pat in l: return str(n)
    bad.append((p,pat)); return '???'
for m in re.finditer(r'([@#])\{([\w./-]+)\|',t):
    if m.start()<i: raise SystemExit('nested')
    e=m.end()
    while True:                       # the first closing brace that leaves the pattern balanced
        e=t.index('}',e); pat=t[m.end():e]
        if pat.count('{')==pat.count('}'): break
        e+=1
    out+=t[i:m.start()]+(m[2]+':' if m[1]=='@' else '')+line(m[2],pat); i=e+1
out+=t[i:]; open(S+'/reviews/tools.md','w').write(out)
print('not found:',bad,'| left:',re.findall(r'[@#]\{[\w./-]+\|',out),'|',len(out.splitlines()),'lines, longest',max(map(len,out.splitlines())),'| findings',len(re.findall(r'^### TLS-',out,re.M)))
