#!/usr/bin/env python3
"""Hot spots and co-change from the history: commits per file, lines churned, fix commits, and pairs changed together."""
import subprocess,collections,sys,re
repo=sys.argv[1]; since=sys.argv[2]
out=subprocess.run(['git','-C',repo,'log','--no-merges','--since',since,'--numstat','--format=@@%h|%s','-M'],capture_output=True,text=True).stdout
commits=[];cur=None
for l in out.split('\n'):
    if l.startswith('@@'):
        h,s=l[2:].split('|',1); cur=(h,s,{}) ; commits.append(cur)
    elif l.strip() and cur:
        a,b,f=l.split('\t'); 
        m=re.search(r'\{(.*?) => (.*?)\}',f)
        if m: f=f.replace(m.group(0),m.group(2)).replace('//','/')
        if ' => ' in f: f=f.split(' => ')[1]
        if a!='-': cur[2][f]=(int(a),int(b))
code=lambda f: f.endswith('.rs') or f.endswith('.cu')
nc=collections.Counter(); lines=collections.Counter(); fix=collections.Counter(); pair=collections.Counter(); sizes=[]
for h,s,fs in commits:
    c=[f for f in fs if code(f) and 'test' not in f and not f.startswith('research')]
    if not c: continue
    sizes.append(len(c))
    isfix=re.search(r'\b(fix|bug|wrong|repair|correct|fail|error)',s,re.I)
    for f in c:
        nc[f]+=1; lines[f]+=sum(fs[f]); 
        if isfix: fix[f]+=1
    if len(c)<=30:
        c.sort()
        for i in range(len(c)):
            for j in range(i+1,len(c)): pair[(c[i],c[j])]+=1
import statistics as st
print('commits with code:',len(sizes),' median files:',st.median(sizes),' mean:',round(st.mean(sizes),1),' share touching >=5 code files:',round(sum(x>=5 for x in sizes)/len(sizes),2),' >=10:',round(sum(x>=10 for x in sizes)/len(sizes),2))
print('\nmost changed files (commits, lines churned, commits whose title names a fix)')
for f,n in nc.most_common(28): print(f'{n:5d} {lines[f]:7d} {fix[f]:4d}  {f}')
print('\npairs changed together (count, share of the less-changed file)')
rows=[(n,n/min(nc[a],nc[b]),a,b) for (a,b),n in pair.items() if n>=8]
rows.sort(key=lambda r:(-r[0]))
for n,s,a,b in rows[:45]: print(f'{n:4d} {s:4.2f}  {a}  +  {b}')
