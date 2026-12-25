import sys; sys.path.insert(0,__import__('os').environ['ROOT']+'/scripts')
from panels import *
D=__import__('os').environ['ROOT']+'/papers/'
P=panels(D+'gzz_expand.svg'); ax=[[-4,-1,2,5,8,11,14],[-4,-1,2,5,8,11],[-4,-1,2,5,8,11,14],[-4,-1,2,5,8,11],[-4,-1,2,5,8,11,14],[-7,-3,1,5,9,13,17]]
names=['CCZ4-u','Z4c-u','CCZ4-d','Z4c-d','BSSNcc','BSSNc']
ts=[2,3,4,5,7,10,13,15,18,20,22,25]
def ours(l):
    import os
    r={}
    if not os.path.exists('out/'+'_'.join(l.split())+'.csv'): return {0:0.}
    for q in open('out/'+'_'.join(l.split())+'.csv'):
        if q[0] in 'TP#': continue
        q=q.split(','); r[float(q[0])+1]=float(q[1])
    return r
import re
def f(c): return ' '.join('%8.2e'%c[t] if t in c else '   -    ' for t in ts)+'  last %g'%max(c)
print(' '*48,' '.join('%8d'%t for t in ts))
jobs=open(sys.argv[1]).read().split('\n')
for i,n in enumerate(names):
    for k,r in enumerate([1,2,4]):
        c={round(t):v for t,v in curve(P,i,[0,10,20,30,40],ax[i],k)}
        print('%-48s'%('PAPER %s rho%d'%(n,r)),f(c))
        for j in jobs:
            q=j.split()
            if len(q)<3 or int(q[1])!=r: continue
            fam={'ccz4':'CCZ4','z4c':'Z4c','d18':'Z4c'}[q[2]]; ud='u' if float(q[4])==0 else 'd'
            if fam+'-'+ud==n: print('  %-46s'%' '.join([q[2]]+q[4:6]+q[8:]),f(ours(j)))
