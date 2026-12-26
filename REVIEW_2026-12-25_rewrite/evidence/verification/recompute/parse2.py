# every stored verdict line: does the printed number meet the printed limit, and does the word agree? (columns split from the right)
import re
R='<REPO>/verification/'
F=r'[-+]?(?:\d+\.?\d*|\.\d+)(?:e[-+]?\d+)?'
for f in ('ten-checks/results/judge.txt','new-checks-0.15/results/judge.txt','blind-checks-0.15/results/judge.txt'):
    n=bad=0; odd=[]
    for l in open(R+f):
        l=l.rstrip(); w=re.search(r'\s(pass|FAIL|PASS|MISSED|UNDECIDED|NOT RUN)$',l)
        if not w: continue
        body=l[:w.start()].rstrip()
        m=re.search(r'\s(to\s'+F+r'|ends\s'+F+r'|none|-?nan|'+F+r')\s+((?:<= |>= )'+F+r'(?: units)?(?:\s\(.*\))?|'+F+' to '+F+r'|(?:lives|finite) to '+F+r')$',body)
        if not m: odd.append(l.strip()[:140]); continue
        v,lim=m[1],m[2]; n+=1; x=[float(q) for q in re.findall(F,lim)]
        if 'lives to' in lim: ok=v.startswith('to') and float(v.split()[1])>=x[0]
        elif 'finite to' in lim: ok=re.fullmatch(F,v) is not None and float(v)>=x[0]
        elif v=='none': ok=True
        elif lim.startswith('<='): ok=abs(float(v))<=x[0]
        elif lim.startswith('>='): ok=float(v.split()[-1])>=x[0]
        else: ok=x[0]<=float(v)<=x[1]
        if ok!=(w[1].lower()=='pass'): bad+=1; print('  DIFFERS:',l.strip()[:190])
    print(f,'verdict lines',n+len(odd),'compared',n,'differ',bad,'not parsed',len(odd),odd[:2])
