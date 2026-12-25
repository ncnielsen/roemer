import math,sys
sys.path.insert(0,'/home/ncn/runs/ten/scripts')
from svg import load
COL={'75.29':1,'50.19':2,'0%':4}
def panels(fn):
    P=load(fn); out=[]; cur=None
    pend=[];curves=[]; sp=[]
    for c,w,p in P:
        xs=[q[0] for q in p]; ys=[q[1] for q in p]
        W=max(xs)-min(xs); H=max(ys)-min(ys)
        if len(p)==2 and (W<.01 and H>50 or H<.01 and W>50) and w=='0.8':
            sp.append((min(xs),max(xs),min(ys),max(ys)))
            if len(sp)==4:
                x0=min(s[0] for s in sp);x1=max(s[1] for s in sp);y0=min(s[2] for s in sp);y1=max(s[3] for s in sp)
                xt=[q[0][0] for l,q in pend if abs(q[0][1]-y1)<.02 or abs(q[1][1]-y1)<.02 if l=='x']
                yt=[q[0][1] for l,q in pend if l=='y']
                out.append(dict(box=(x0,x1,y0,y1),xt=xt,yt=yt,c=curves)); pend=[];curves=[];sp=[]
        elif len(p)==2 and w=='0.8' and abs(max(W,H)-3.5)<.02: pend.append(('x' if W<.01 else 'y',p))
        elif w not in('0.8','0.6') : curves.append((c.split(',')[0][4:],p))
    return out
def lin(t,v,x): 
    n=len(t); mx=sum(t)/n;mv=sum(v)/n
    b=sum((a-mx)*(c-mv) for a,c in zip(t,v))/sum((a-mx)**2 for a in t)
    return mv+b*(x-mx)
def curve(P,i,xv,yv,k,log=True):
    """panel i, curve k -> list of (t,value)"""
    p=P[i]; r=[]
    assert len(p['xt'])==len(xv) and len(p['yt'])==len(yv),(len(p['xt']),len(p['yt']))
    for x,y in p['c'][k][1]:
        v=lin(p['yt'],yv,y); r.append((lin(p['xt'],xv,x),10**v if log else v))
    return r
def at(c,t,log=True):
    for (a,b),(d,e) in zip(c,c[1:]):
        if a-.02<=t<=d+.02 and d>a:
            f=(t-a)/(d-a)
            return b*(e/b)**f if log else b+(e-b)*f
    return None
def show(fn):
    for i,p in enumerate(panels(fn)): print(i,['%.1f'%v for v in p['box']],len(p['xt']),['%.1f'%y for y in p['yt']],[(c,len(q)) for c,q in p['c']])
