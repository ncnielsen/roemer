import sys; sys.path.insert(0,__import__('os').environ['ROOT']+'/scripts')
from panels import *
import os,glob
P=panels(__import__('os').environ['ROOT']+'/papers/gzz_contract.svg'); X=[0,200,400,600,800,1000]
pk={}
for i,n in enumerate(['CCZ4-u','Z4c-u','CCZ4-d','Z4c-d','BSSNcc','BSSNc']):
    for k,r in enumerate([1,2,4]): pk[n,r]=curve(P,i,X,[-6,-5,-4,-3,-2,-1],k)
W=[(0,30),(30,100),(100,300),(300,600),(900,1000)]
def mx(c): return [max([v for t,v in c if a<=t<=b],default=float('nan')) for a,b in W]+[max(v for t,v in c)]
def ours(f): 
    c=[]
    for q in open(f):
        if q[0] in 'TP#': continue
        q=q.split(','); c.append((float(q[0]),float(q[1])))
    return c
if __name__=='__main__':
    print(' '*60,W)
    for r in (1,2,4):
        for fam in ('Z4c','CCZ4'):
            for ud in 'ud':
                p=mx(pk[fam+'-'+ud,r]); print('PAPER %s-%s rho%d %s'%(fam,ud,r,' '.join('%.2e'%v for v in p)))
                for f in sorted(glob.glob('out/gowdy-collapsing_%d_*.csv'%r)):
                    q=os.path.basename(f)[:-4].split('_'); 
                    if {'ccz4':'CCZ4'}.get(q[2],'Z4c')!=fam or (float(q[4])==0)!=(ud=='u'): continue
                    m=mx(ours(f)); print('   %-75s ratio %s'%(' '.join([q[2],'kappa='+q[4],'sigma='+q[3],'C='+q[5]]+q[8:]),' '.join('%.2f'%(a/b) for a,b in zip(m,p))))
