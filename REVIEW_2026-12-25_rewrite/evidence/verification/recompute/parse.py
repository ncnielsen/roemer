# does every number printed in a stored judgement meet the limit printed beside it, and does the word agree?
import re,sys
R='<REPO>/verification/'
num=r'[-+]?(?:\d+\.?\d*|\.\d+)(?:e[-+]?\d+)?'
for f in ('ten-checks/results/judge.txt','new-checks-0.15/results/judge.txt','blind-checks-0.15/results/judge.txt'):
    n=bad=skip=0; words={}
    for l in open(R+f):
        m=re.search(r'\s('+num+r'|to '+num+r'|ends '+num+r'|none|nan)\s+(<= |>= |lives to )?('+num+r')(?: to ('+num+r'))?.*?\b(pass|FAIL|PASS|MISSED|UNDECIDED)\s*$',l.rstrip())
        w=re.search(r'\b(pass|FAIL|PASS|MISSED|UNDECIDED|NOT RUN)\s*$',l.rstrip())
        if not w: continue
        words[w[1]]=words.get(w[1],0)+1
        if not m: skip+=1; print('  not parsed:',l.strip()[:150]) if skip<=3 else None; continue
        v,op,a,b,word=m.groups(); n+=1; a=float(a)
        try:
            if v.startswith('to '): ok=float(v[3:])>=a
            elif v.startswith('ends '): ok=(op=='>= ' and float(v[5:])>=a)
            elif v=='none': ok=True
            else:
                x=float(v); ok= (a<=x<=float(b)) if b else (abs(x)<=a if op=='<= ' else x>=a)
        except Exception as e: ok=None
        if ok is not None and ok!=(word.lower()=='pass'): bad+=1; print('  DISAGREES:',l.strip()[:170])
    print(f,'judged lines',words,'parsed',n,'disagree',bad,'not parsed',skip)
