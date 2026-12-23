import numpy as np
from teukolsky import f_out
def parts(r,M): R=r*(1+M/2/r)**2; return R,(1+M/2/r)**4,1/(1-2*M/R)
print('M=1: r, vectors, tetrad, both; E')
for r in (30.,50.,100.):
    R,v,t=parts(r,1.);
    for w in (.1,.2,.55):
        f=abs(f_out(2,w,1.,np.array([R]))[0]);print(r,w,'near %.4f total amp %.4f E %.4f | vectors amp %.4f E %.4f | psi4 observer (coordinate r) E %.4f'%(f,v*t*f,(v*t*f)**2,v,v*v,(v*t*f*r/R)**2))
def poly(rr,M,o,w,vec=True):
    P=[parts(r,M) for r in rr];x=np.array([1/p[0] for p in P]);f=f_out(2,w,M,np.array([p[0] for p in P]))
    y=np.array([(p[1] if vec else 1)*p[2] for p in P])*f
    return abs(np.linalg.lstsq(np.vander(x,o+1,increasing=True).astype(complex),y,rcond=None)[0][0])
for nm,rr,M in (('R1',(30.,40.,50.),1.01),('head-on 12.74',(25.,30.,35.,40.,45.),1.),('head-on far',(10.,15.,20.,25.,30.),1.),('head-on big',(10.,14.,18.),1.),('p13808 ',(30.,40.,50.),1.),('BNS bench',(100.,200.,300.,400.),3.),('APR',(100.,150.,200.,300.),2.7)):
    for w in ((.1,.2,.55) if M<1.5 else (.018,.04)):
        print(nm,'w',w,*['order %d: E %.4f (vectors right %.4f)'%(o,poly(rr,M,o,w)**2,poly(rr,M,o,w,False)**2) for o in (1,2)])
R,v,t=parts(400.,3.);print('BNS r=400',v,t,v*t,f_out(2,.041,3.,np.array([R])))
for r in (100.,150.,200.,300.):
    R,v,t=parts(r,2.7);print('APR',r,v,t,v*t)
print('headon w=.37',[ (o,poly((25.,30.,35.,40.,45.),1.,o,.37)**2,poly((25.,30.,35.,40.,45.),1.,o,.37,False)**2) for o in (1,2)])
R,v,t=parts(10.,1.);f=abs(f_out(2,.37,1.,np.array([R]))[0]);print('r=10 w=.37 vectors^2',v*v,'tet^2',t*t,'near^2',f*f)
M=1.44
for r in (60.,90.,120.):
    R,v,t=parts(r,M);print('boson',r,'vectors^2 %.4f all^2 (coord r) %.4f'%(v*v,(v*t*r/R)**2))
