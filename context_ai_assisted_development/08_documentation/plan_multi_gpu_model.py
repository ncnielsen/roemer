"""Performance model of plan_multi_gpu.md (section 3): one run on several GPUs. Plain arithmetic, no card needed.

    python3 plan_multi_gpu_model.py

Measured inputs: the RTX 4090's 22.5 ns per point and RK stage in a tree (calibrated below against
benchmarks/regression/logs/release_0.12.0.log), the H100's 5.2 (from binary_r1f.h5 and binary_r1m.h5), the observers'
downloads (1.2 GB/s). Assumed, to be measured: 5 us per launch, 15 GB/s each way between cards through host memory,
200 GB/s with NVLink. "x a/b": speed-up with the halo copies overlapped with the kernels / not overlapped. "tot" has
the leaner downloads of step S6, "now-host" today's. Prices: the repository's records (community cards, December 2026).
"""
from math import ceil,sqrt
def merged(nc,h,sep):   # RefinedTree::merge: half = d + hw rounded up to 2h
    hw=(nc-1)/2*h; need=sep/2+hw
    half=ceil(need/(2*h)-1e-9)*2*h
    return round(2*half/h)+1
class Lay:
    def __init__(s,name,h0,nc,nch,levels,c=4,D=80.,common=None):
        s.name,s.h0,s.nc,s.nch,s.L,s.c=name,h0,nc,nch,levels,c
    def boxes(s,k):  # first k chain levels merged
        out=[(l,s.nc,1) for l in range(s.c)]
        for j,l in enumerate(range(s.c,s.L)):
            h=s.h0/2**l
            if j<k:
                hw=(s.nch-1)/2*h
                sep=min(6.5,2*hw*1.18)   # merges when |dx| = 2 hw; 1.18: the first merge of R1 (6.5 against 5.5)
                out.append((l,merged(s.nch,h,sep),1))
            else: out.append((l,s.nch,2))
        return out
    def steps(s,l): return 2**l/(0.25*s.h0)
    def pts(s,k): return sum(n**3*m for l,n,m in s.boxes(k))
    def work(s,k): return sum(n**3*m*s.steps(l) for l,n,m in s.boxes(k))
# time spent per number of merged levels: R1 log: 13,125,20,92 M; deeper chains keep separate until closer.
def phases(lay):
    nl=lay.L-lay.c
    # (chain half-width at level) -> time of merging, from R1's log: hw 2.75 at 13, 1.375 at 138, 0.6875 at 158; deeper: at 162
    t=[]
    for j in range(nl):
        hw=(lay.nch-1)/2*lay.h0/2**(lay.c+j)
        t.append(13 if hw>2 else 138 if hw>1 else 158 if hw>0.5 else 162)
    e=[0]+t+[250]
    return [e[i+1]-e[i] for i in range(nl+1)]
cards={'4090':dict(c=22.5e-9,bw=15e9,price=.34,mem=24e9,tl=5e-6,mbw=0.8e12),
       'L40S':dict(c=22.5e-9,bw=15e9,price=.79,mem=48e9,tl=5e-6,mbw=0.7e12),
       'A100':dict(c=9.5e-9,bw=15e9,price=1.39,mem=80e9,tl=5e-6,mbw=1.6e12),
       'H100':dict(c=5.2e-9,bw=15e9,price=2.69,mem=80e9,tl=5e-6,mbw=2.5e12),
       'H100nv':dict(c=5.2e-9,bw=200e9,price=2.69,mem=80e9,tl=5e-6,mbw=2.5e12)}
NF=22
def pieces(n,b): 
    k=max(1,round(n/b)); q,r=divmod(n,k); return [q+1]*r+[q]*(k-r)
def stage(n,m,G,card,b,overlap=True):
    """seconds per RK stage of m boxes of n^3 on G cards, blocks of about b"""
    p=pieces(n,b); k=len(p); N=k**3*m
    bmax=p[0]
    # contiguous assignment: a card holds at most ceil(N/G) blocks
    per=ceil(N/G)
    pts=min(per*bmax**3, n**3*m if G==1 else 9e99)
    if G==1: pts=n**3*m
    t=pts*card['c']+per*3*card['tl']
    ghost=sum((x+6) for x in p)**3-n**3 if k>1 else 0
    t+=2*ghost*m/G*8*NF/card['mbw']
    if G==1: return t,0
    # cross-card halo of one card: its territory is a brick of per blocks; surface shared with other cards
    vol=n**3*m/G; 
    if G<=m: x=0.0
    else:
        g=G/m   # cards per box
        # bisect: 2->1 face, 4->2 faces, 8->3 faces
        faces={1:0,2:1,4:2,8:3}[int(g)]
        dims=[n,n,n]
        for a in range({1:0,2:1,4:2,8:3}[int(g)]): dims[a]/=2
        x=0
        for a in range(faces):
            o=[dims[i]+6 for i in range(3) if i!=a]; x+=3*o[0]*o[1]
    comm=x*8*NF/card['bw']+ (40e-6 if x>0 else 0)
    return (max(t,comm)+20e-6 if overlap else t+comm),x*8*NF
def perM(lay,k,G,card,b,overlap=True):
    s=0;h=0
    for l,n,m in lay.boxes(k):
        t,x=stage(n,m,G,card,b,overlap)
        # inter-level traffic: restriction (this level -> parent, once per step) + parent patches (3 states per two steps)
        if G>1 and l>0:
            r=((n-12)/2)**3*m; band=6*(n/2)**2*6*m
            t4=(r*0.5*(1-1/G)+1.0*band*(1-1/G))*8*NF/card['bw']/ (G/2) 
        else: t4=0
        s+=lay.steps(l)*(4*t+t4); h+=lay.steps(l)*4*x
    return s,h
def host(lay,k,fast=False):
    # observers download u and older once per M at 1.2 GB/s (R1: 1.16 s/M at a mean 3.9 M points), 0.35 s/M other
    par=lay.pts(k)
    if fast: return 0.35+ par*8*NF/10e9
    return 0.35+par*2*8*NF/1.2e9
R1=Lay('R1 M/32',2.,81,45,7);R1f=Lay('R1 M/48',4/3,121,69,7);R64=Lay('R1 M/64',1.,161,89,7);R96=Lay('R1 M/96',2/3,241,133,7)
T1=Lay('deep: M/32 grid + 3 levels',2.,81,45,10);T2=Lay('balanced: M/64 grid + 2 levels',1.,161,89,9);
R256=Lay('uniform M/256',.25,641,353,7)
class Cust(Lay):
    def __init__(s,name,h0,bx,T): s.name=name;s.h0=h0;s.bx=bx;s.T=T
    def boxes(s,k): return s.bx[k]
meas=[6.6,8.57,14.2,21.2]
print("R1 on the RTX 4090, s per M by number of merged levels: model, measured")
for k in range(4): print(k, round(R1.work(k)*4*cards['4090']['c']+host(R1,k),2), meas[k])
print("whole boxes only, best speed-up on any number of cards:", [round(R1.work(k)/sum(n**3*R1.steps(l) for l,n,m in R1.boxes(k)),2) for k in range(4)])
c4=[(l,161,1) for l in range(4)]
pre=c4+[(4,89,2),(5,89,2),(6,113,2),(7,209,2),(8,353,2)]
mid=c4+[(4,193,1),(5,89,2),(6,113,2),(7,209,2),(8,353,2)]
post=c4+[(4,193,1),(5,193,1),(6,241,1),(7,449,1),(8,769,1)]
iso=[(l,225,1) for l in range(6)]+[(l,353,1) for l in (6,7,8)]
isod=[(l,161,1) for l in range(4)]+[(l,89,1) for l in range(4,9)]
runs=[(R1,phases(R1)),(R1f,phases(R1f)),(R64,phases(R64)),(R96,phases(R96)),(T1,phases(T1)),(T2,phases(T2)),
 (Cust('iso deep-balanced',1.,[isod],1),[50]),(Cust('iso horizon-cover .0039',1.,[iso],1),[5]),(Cust('T4 pre-merger',1.,[pre,mid],1),[13,145]),(Cust('T4 post',1.,[post],1),[92]),(R256,phases(R256))]
for lay,ph in runs:
    K=len(ph)-1; pts=[lay.pts(k) for k in range(K+1)]; w=sum(lay.work(k)*p for k,p in enumerate(ph))
    P=pts[-1]; bx=lay.boxes(K); fin=bx[-1][1]**3*bx[-1][2]; big=max(n**3*m for l,n,m in bx)
    lean=((P*1.42+(P-fin)*2)*176+big*3*1.42*176)/1e9
    print(f"\n{lay.name}: pts {pts[0]/1e6:.1f}/{P/1e6:.1f}M mem now {pts[0]*1240/1e9:.0f}/{P*1240/1e9:.0f} lean {lean:.0f} GB; work {w/1e9:.0f} G pt-steps over {sum(ph)} M")
    for cn in ('4090','H100','H100nv'):
        card=cards[cn]; out=[]; base=None
        for G in (1,2,4,8):
            if G==1 : b=9999; ev=sum(perM(lay,k,1,card,b)[0]*p for k,p in enumerate(ph))
            else: ev,b=min((sum(perM(lay,k,G,card,b)[0]*p for k,p in enumerate(ph)),b) for b in (32,48,64,96,128))
            base=base or ev; no=sum(perM(lay,k,G,card,b,False)[0]*p for k,p in enumerate(ph))
            hf=sum(host(lay,k,True)*p for k,p in enumerate(ph)); hn=sum(host(lay,k)*p for k,p in enumerate(ph))
            out.append(f"G{G} {ev/3600:.2f}h x{base/ev:.2f}/{base/no:.2f} b{b} tot {(ev+hf)/3600:.2f} (now-host {(ev+hn)/3600:.2f}) ${(ev+hf)/3600*G*card['price']:.0f} last {perM(lay,K,G,card,b)[0]:.1f}s/M first {perM(lay,0,G,card,b)[0]:.1f} halo {perM(lay,K,G,card,b)[1]/1e9:.0f}GB/M")
        print(' ',cn); [print('    ',o) for o in out]
# halo per stage for the finest merged boxes
for n in (97,153,193,289):
    print(n,'halo MB one way per card, stage: 2 cards %.1f 4 %.1f 8 %.1f'%tuple(stage(n,1,G,cards['4090'],48)[1]/1e6 for G in (2,4,8)), 'compute ms 4090',[round(n**3*22.5e-6/G,1) for G in (2,4,8)],'H100',[round(n**3*5.2e-6/G,2) for G in (2,4,8)])
