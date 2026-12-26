# Own field equations of S = int sqrt(-g) [ R/2 - (dphi)^2/2 + beta(phi) GB ], checked by the Bianchi identity
# nabla^a E_ab = -(box phi + beta' GB) d_b phi  on a random analytic metric (mpmath, 60 digits, finite differences 1e-15).
import mpmath as mp, random, itertools
mp.mp.dps = 60
random.seed(5)
R4 = range(4)
def rnd(s): return mp.mpf(random.uniform(-s,s))
amp = [[[rnd(0.08) for k in range(3)] for b in R4] for a in R4]
kv = [[[ [rnd(1.2) for c in R4] for k in range(3)] for b in R4] for a in R4]
ph = [[[rnd(3) for k in range(3)] for b in R4] for a in R4]
eta = [mp.mpf(-1),mp.mpf(1),mp.mpf(1),mp.mpf(1)]
def metric(x):
    g = mp.matrix(4,4)
    for a in R4:
        for b in range(a,4):
            v = eta[a] if a==b else mp.mpf(0)
            for k in range(3): v += amp[a][b][k]*mp.sin(sum(kv[a][b][k][c]*x[c] for c in R4)+ph[a][b][k])
            g[a,b]=v; g[b,a]=v
    return g
pk = [[rnd(1.0) for c in R4] for k in range(3)]; pp=[rnd(3) for k in range(3)]; pa=[rnd(0.4) for k in range(3)]
def phi(x): return sum(pa[k]*mp.sin(sum(pk[k][c]*x[c] for c in R4)+pp[k]) for k in range(3))
lam, mu = mp.mpf('0.37'), mp.mpf('0.21')
beta = lambda p: lam*p+mu*p**2; b1f = lambda p: lam+2*mu*p; b2f = lambda p: 2*mu
h = mp.mpf(10)**(-14)
def shift(x,c,s): y=list(x); y[c]+=s; return y
def d1(f,x,c): return (f(shift(x,c,h))-f(shift(x,c,-h)))/(2*h)
def geometry(x):
    g = metric(x); gi = g**-1
    dg = [d1(metric,x,c) for c in R4]
    def gd(c): return lambda y: d1(metric,y,c)
    ddg = [[None]*4 for _ in R4]
    for c in R4:
        for d in range(c,4):
            if c==d: m=(metric(shift(x,c,h))-2*g+metric(shift(x,c,-h)))/h**2
            else: m=(metric(shift(shift(x,c,h),d,h))-metric(shift(shift(x,c,h),d,-h))-metric(shift(shift(x,c,-h),d,h))+metric(shift(shift(x,c,-h),d,-h)))/(4*h*h)
            ddg[c][d]=m; ddg[d][c]=m
    Gl = [[[ (dg[b][d,c]+dg[c][d,b]-dg[d][b,c])/2 for c in R4] for b in R4] for d in R4]
    G = [[[ sum(gi[a,d]*Gl[d][b][c] for d in R4) for c in R4] for b in R4] for a in R4]
    # R_abcd = 1/2 (d_b d_c g_ad + d_a d_d g_bc - d_a d_c g_bd - d_b d_d g_ac) + g_ef (G^e_bc G^f_ad - G^e_bd G^f_ac)
    Rm = {}
    for a,b,c,d in itertools.product(R4,repeat=4):
        s = (ddg[b][c][a,d]+ddg[a][d][b,c]-ddg[a][c][b,d]-ddg[b][d][a,c])/2
        s += sum(G[e][b][c]*Gl[e][a][d]-G[e][b][d]*Gl[e][a][c] for e in R4)
        Rm[a,b,c,d]=s
    Ric = mp.matrix(4,4)
    for b in R4:
        for d in R4: Ric[b,d]=sum(gi[a,c]*Rm[a,b,c,d] for a in R4 for c in R4)
    Rs = sum(gi[a,b]*Ric[a,b] for a in R4 for b in R4)
    return g,gi,G,Rm,Ric,Rs
def parts(x):
    g,gi,G,Rm,Ric,Rs = geometry(x)
    # raise all
    up = dict(Rm)
    for pos in range(4):
        n={}
        for i in itertools.product(R4,repeat=4):
            s=mp.mpf(0)
            for e in R4:
                j=list(i); j[pos]=e; s+=gi[i[pos],e]*up[tuple(j)]
            n[i]=s
        up=n
    ricu = gi*Ric*gi
    GB = sum(Rm[i]*up[i] for i in Rm)-4*sum(Ric[a,b]*ricu[a,b] for a in R4 for b in R4)+Rs**2
    p0 = phi(x); dp=[d1(phi,x,c) for c in R4]
    ddp=[[None]*4 for _ in R4]
    for c in R4:
        for d in range(c,4):
            if c==d: v=(phi(shift(x,c,h))-2*p0+phi(shift(x,c,-h)))/h**2
            else: v=(phi(shift(shift(x,c,h),d,h))-phi(shift(shift(x,c,h),d,-h))-phi(shift(shift(x,c,-h),d,h))+phi(shift(shift(x,c,-h),d,-h)))/(4*h*h)
            ddp[c][d]=v; ddp[d][c]=v
    hs = mp.matrix(4,4); B = mp.matrix(4,4)
    for a in R4:
        for b in R4:
            hs[a,b]=ddp[a][b]-sum(G[e][a][b]*dp[e] for e in R4)
            B[a,b]=b1f(p0)*hs[a,b]+b2f(p0)*dp[a]*dp[b]
    box = sum(gi[a,b]*hs[a,b] for a in R4 for b in R4)
    Bu = gi*B*gi
    # double dual P_acbd = R_acbd - (g_ab R_cd - g_ad R_cb - g_cb R_ad + g_cd R_ab) + R/2 (g_ab g_cd - g_ad g_cb)
    PB = mp.matrix(4,4)
    for a in R4:
        for b in R4:
            s=mp.mpf(0)
            for c in R4:
                for d in R4:
                    P = Rm[a,c,b,d]-(g[a,b]*Ric[c,d]-g[a,d]*Ric[c,b]-g[c,b]*Ric[a,d]+g[c,d]*Ric[a,b])+Rs/2*(g[a,b]*g[c,d]-g[a,d]*g[c,b])
                    s+=P*Bu[c,d]
            PB[a,b]=s
    X = sum(gi[a,b]*dp[a]*dp[b] for a in R4 for b in R4)
    E0 = mp.matrix(4,4)
    for a in R4:
        for b in R4: E0[a,b]=Ric[a,b]-g[a,b]*Rs/2-dp[a]*dp[b]+g[a,b]*X/2
    return g,gi,G,Ric,Rs,GB,p0,dp,box,B,Bu,PB,E0,Rm
def div(f,x,H=mp.mpf(10)**(-8)):
    # nabla^a T_ab, fourth-order differences of the outer derivative
    g,gi,G = geometry(x)[:3]; T=f(x)
    dT=[ (8*(f(shift(x,c,H))-f(shift(x,c,-H)))-(f(shift(x,c,2*H))-f(shift(x,c,-2*H))))/(12*H) for c in R4]
    return [ sum(gi[a,c]*(dT[c][a,b]-sum(G[e][c][a]*T[e,b]+G[e][c][b]*T[a,e] for e in R4)) for a in R4 for c in R4) for b in R4]
if __name__=='__main__':
    x=[mp.mpf('0.3'),mp.mpf('-0.2'),mp.mpf('0.5'),mp.mpf('0.1')]
    g,gi,G,Ric,Rs,GB,p0,dp,box,B,Bu,PB,E0,Rm = parts(x)
    dPB = div(lambda y: parts(y)[11],x)
    print('nabla^a(P_acbd B^cd) / (GB d_b beta):',[mp.nstr(dPB[b]/(GB*b1f(p0)*dp[b]),12) for b in R4])
    dE0 = div(lambda y: parts(y)[12],x)
    print('nabla^a(G_ab - T_ab) / (-box phi d_b phi):',[mp.nstr(dE0[b]/(-box*dp[b]),12) for b in R4])
    # the module's expanded terms (doc of sgb/equations.rs) against Q_ab - g_ab Q/2 with Q = c P_acbd B^cd
    trB = sum(gi[a,b]*B[a,b] for a in R4 for b in R4); RB = sum(Ric[a,b]*Bu[a,b] for a in R4 for b in R4)
    mix = B*gi*Ric
    for c1 in (8,-8,4,-4):
        Q = c1*PB; tr = sum(gi[a,b]*Q[a,b] for a in R4 for b in R4); worst=mp.mpf(0)
        for i in R4:
            for k in R4:
                rb = sum(Rm[c,i,d,k]*Bu[c,d] for c in R4 for d in R4)   # R_cida... index order fixed below
                doc = 8*(sum(Rm[c,i,d,k]*Bu[c,d] for c in R4 for d in R4)-trB*Ric[i,k]+mix[i,k]+mix[k,i])+g[i,k]*(2*Rs*trB-4*RB)-4*Rs*B[i,k]
                worst=max(worst,abs(doc-(Q[i,k]-g[i,k]*tr/2)))
        print('c1 =',c1,': largest |module terms - trace-reversed c1 P.B| =',mp.nstr(worst,5))
