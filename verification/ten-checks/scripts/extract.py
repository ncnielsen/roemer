import sys,math,json
sys.path.insert(0,'/home/ncn/runs/ten/scripts')
from panels import *
D='/home/ncn/runs/ten/papers/'
X=[0,200,400,600,800,1000]; pi=math.pi
def unwrap(c):
    r=[c[0]]; off=0; prev=c[0][1]
    for t,v in c[1:]:
        if v-prev>4: off-=2*pi
        if v-prev<-4: off+=2*pi
        prev=v; r.append((t,v+off))
    return r
def med(c,t0,t1):
    s=sorted(v for t,v in c if t0<=t<=t1); return s[len(s)//2] if s else None
out={}
def rec(name,c,ts,log=True):
    out[name]={str(t):at(c,t,log) for t in ts}
    print(name,' '.join('%g:%s'%(t,'-' if at(c,t,log) is None else '%.3g'%at(c,t,log)) for t in ts),' end %.1f'%c[-1][0])
R=[1,2,4]
ph=[pi/2,pi,0,-pi/2,-pi]
T=[50,100,200,300,400,500,600,700,800,900,1000]
P=panels(D+'gauge_CCZ4-d_pao.svg')
print('order check of phase ticks', P[0]['yt'])
for k,r in enumerate(R):
    rec('gauge CCZ4-d phase gtt rho%d'%r,unwrap(curve(P,0,X,ph,k,False)),T,False)
    rec('gauge CCZ4-d phase gzz rho%d'%r,unwrap(curve(P,3,X,ph,k,False)),T,False)
    rec('gauge CCZ4-d amp gtt rho%d'%r,curve(P,1,X,[-6,-4,-2],k),T)
    rec('gauge CCZ4-d amp gzz rho%d'%r,curve(P,4,X,[-6,-4,-2,0],k),T)
    rec('gauge CCZ4-d off gtt rho%d'%r,curve(P,2,X,[-15,-11,-7,-3],k),T)
    rec('gauge CCZ4-d off gzz rho%d'%r,curve(P,5,X,[-15,-11,-7,-3,1],k),T)
P=panels(D+'shifted_CCZ4-d_pao.svg')
for k,r in enumerate(R):
    rec('shifted CCZ4-d phase gzz rho%d'%r,unwrap(curve(P,3,X,ph,k,False)),T,False)
    rec('shifted CCZ4-d amp gzz rho%d'%r,curve(P,4,X,[-6,-3,0],k),T)
    rec('shifted CCZ4-d off gzz rho%d'%r,curve(P,5,X,[-13,-7,-1],k),T)
P=panels(D+'gauge_Linf_error_gtt_align.svg')
for i,n,y in [(0,'CCZ4-u',[-7,-5,-3,-1]),(1,'Z4c-u',[-7,-5,-3,-1]),(2,'CCZ4-d',[-8,-7,-6,-5,-4,-3,-2,-1]),(3,'Z4c-d',[-7,-5,-3,-1])]:
    for k,r in enumerate(R): rec('gauge Linf dgtt %s rho%d'%(n,r),curve(P,i,X,y,k),[10,20,50,100,150,200,250,300,400,500,1000])
P=panels(D+'gowdy_Linf_error_gzz_expand.svg')
X4=[0,10,20,30,40]
for i,n,y in [(0,'CCZ4-u',[-4,-1,2,5,8,11,14]),(1,'Z4c-u',[-4,-1,2,5,8,11]),(2,'CCZ4-d',[-4,-1,2,5,8,11,14]),(3,'Z4c-d',[-4,-1,2,5,8,11])]:
    for k,r in enumerate(R): rec('gowdy-exp Linf dgzz %s rho%d'%(n,r),curve(P,i,X4,y,k),[2,3,5,8,10,15,20,25])
P=panels(D+'gowdy_Linf_error_gzz_contract.svg')
for i,n in [(0,'CCZ4-u'),(1,'Z4c-u'),(2,'CCZ4-d'),(3,'Z4c-d')]:
    for k,r in enumerate(R):
        c=curve(P,i,X,[-6,-5,-4,-3,-2,-1],k); rec('gowdy-con Linf dgzz %s rho%d'%(n,r),c,[200,400,600,800,960])
        print('   max %.3g  last %.3g at %.0f ; max in 900..1000 %.3g'%(max(v for t,v in c),c[-1][1],c[-1][0],max(v for t,v in c if t>900)))
        out['gowdy-con Linf dgzz %s rho%d max'%(n,r)]=max(v for t,v in c); out['gowdy-con Linf dgzz %s rho%d max900'%(n,r)]=max(v for t,v in c if t>900)
P=panels(D+'gowdy_Linf_H_contract.svg')
for i,n,y in [(2,'CCZ4-d',[-12,-10,-8,-6,-4]),(3,'Z4c-d',[-12,-10,-8,-6,-4,-2])]:
    for k,r in enumerate(R):
        c=curve(P,i,X,y,k); m=max(v for t,v in c if t>900); print('gowdy-con H %s rho%d max900 %.3g'%(n,r,m)); out['gowdy-con H %s rho%d max900'%(n,r)]=m
X5=[0,250,500,750,1000]
for sch,ya,yo in [('CCZ4-d',{0:[-7,-5,-3],3:[-8,-6,-4]},{0:[-14,-9,-4],3:[-14,-9,-4]}),('Z4c-d',{0:[-8,-6,-4],3:[-7,-5,-3]},{0:[-14,-9,-4],3:[-14,-9,-4]})]:
    P=panels(D+'lin_%s_gxx_pao.svg'%sch)
    for g,n in [(0,'GEO-ZERO'),(3,'HARM-ZERO')]:
        print(P[3*g]['yt'],P[3*g+1]['yt'])
        for k,r in enumerate(R):
            rec('linear %s %s phase rho%d'%(sch,n,r),curve(P,3*g,X5,[-.0075,-.005,-.0025,0],k,False),[500,1000],False)
            rec('linear %s %s amp rho%d'%(sch,n,r),curve(P,3*g+1,X5,ya[g],k),[500,1000])
            rec('linear %s %s off rho%d'%(sch,n,r),curve(P,3*g+2,X5,yo[g],k),[500,1000])
X6=[0,2.5,5,7.5,10]
for sch in ['CCZ4-d','CCZ4-u']:
    P=panels(D+'foro_%s_g.svg'%sch)
    for k,r in enumerate(R):
        c=curve(P,3,X6,[-11,-10,-9],k)
        for a,b in [(1,1.5),(4.75,5.25),(9.5,10)]:
            m=med(c,a,b); out['robust %s HARM-ZERO rho%d t%g'%(sch,r,b)]=m; print('robust %s HARM-ZERO rho%d median %g-%g %.3g'%(sch,r,a,b,m),end='; ')
        print()
json.dump(out,open('/home/ncn/runs/ten/paper_curves.json','w'),indent=1)
