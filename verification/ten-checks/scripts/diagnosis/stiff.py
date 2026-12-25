import re,math
A=[]
for q in open('out/gowdy-expanding_2_z4c_0.05_1_0.25_45_algebraic_kscale=none.csv'):
    if q[0] in 'TP#': continue
    q=q.split(','); A.append((float(q[0])+1,float(q[4])))
def t_of(al):
    for (a,x),(b,y) in zip(A,A[1:]):
        if x<=al<=y: return a+(b-a)*math.log(al/x)/math.log(y/x)
for l in open('j7d.txt'):
    w=l.split(); r=int(w[1]);k=float(w[4]);c=float(w[5]); rate=(1 if 'ktheta=1' in l else 2)*k
    try: s=open('out/'+'_'.join(w)+'.csv').read()
    except OSError: continue
    e=re.search(r'crash.*= (\S+)',s)
    print(' '.join(w[1:]),'| limit reached t=%.2f'%t_of(2.785/(rate*c/50/r)),'| non-finite at t=%s'%(float(e.group(1))+1 if e else None))
