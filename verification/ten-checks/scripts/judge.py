"""Applies the marks of ../plan_marks.md (rows 1-8) to the output of solver/examples/ten_checks_testbeds.rs.  python3 judge.py FOLDER
A run that is missing, stops early without saying that it crashed, skips an output or holds a value that is not finite is not judged: every mark that needs it is
counted as missing. The exit code is 0 only if all MARKS marks pass."""
import sys,math,os
D=sys.argv[1]; pi=math.pi
C=dict(T=0,phase=1,dF1=2,F0=3,linf=4,rel=5,tt=6,amin=7,amax=8,Hinf=9,H2=10); COLUMNS=12
UNDEFINED={'robust-stability':('dF1',)}  # no wave at the start: a relative change of its amplitude does not exist
MARKS=162
def broken(test,rest,rows,crash):
    """what is wrong with the output of one run, or None"""
    if not rows: return 'no rows'
    if any(len(x)!=COLUMNS for x in rows): return 'a row with too few or too many columns'
    f=rest.replace('_full','').split('_'); T=float(f[3]); step=float(f[5]) if len(f)>5 else 1.
    if any(abs(x[0]-i*step)>1e-6 for i,x in enumerate(rows)): return 'an output is missing or out of order'
    stop=T if crash is None else crash-step
    if abs(rows[-1][0]-stop)>1e-6: return 'stops at %g without a crash, %g asked'%(rows[-1][0],T) if crash is None else 'last output %g, crash at %g'%(rows[-1][0],crash)
    skip=UNDEFINED.get(test,())
    for x in rows:
        for c,i in C.items():
            if c not in skip and not math.isfinite(x[i]): return '%s is not finite at T = %g'%(c,x[0])
def load(test,rho,s,rest):
    f=os.path.join(D,'%s_%d_%s_%s.csv'%(test,rho,s,rest))
    if not os.path.exists(f): return None
    rows=[];crash=None
    for l in open(f):
        l=l.strip()
        if l.startswith('# crash'): crash=float(l.split('=')[1])
        elif l and l[0].isdigit(): rows.append([float(x) for x in l.split(',')])
    why=broken(test,rest,rows,crash)
    if why: print('---- broken',os.path.basename(f),why); return None
    return rows,crash
def at(r,T,c):
    for x in r[0]:
        if abs(x[0]-T)<1e-6: return x[C[c]]
    return float('nan')
def med(r,a,b,c): v=sorted(x[C[c]] for x in r[0] if a-1e-9<=x[0]<=b+1e-9); return v[len(v)//2] if v else float('nan')
def end(r,limit=None,c='linf'):
    """crossing time of the last good row before a crash (non-finite, or column c above the limit)"""
    for x in r[0]:
        if limit is not None and not x[C[c]]<=limit: return x[0]
    return r[1] if r[1] is not None else None
N=dict(ok=0,fail=0)
def mark(row,what,val,ok,lim):
    N['ok' if ok else 'fail']+=1; print('%-4s %-58s %-12s %-22s %s'%(row,what,('%.3g'%val if isinstance(val,float) else val),lim,'pass' if ok else 'FAIL'))
def le(row,what,v,l): mark(row,what,abs(v),abs(v)<=l,'<= %.3g'%l)
def band(row,what,v,a=3.5,b=4.5): mark(row,what,v,a<=v<=b,'%.3g to %.3g'%(a,b))
def order(a,b): return math.log2(abs(a)/abs(b)) if a==a and b==b and a and b else float('nan')
def info(row,what,v): print('%-4s %-58s %s'%(row,what,v))
def alive(row,what,r,T=1000,limit=None,c='linf'):
    e=end(r,limit,c); mark(row,what,'to %g'%r[0][-1][0] if e is None else 'ends %g'%e,e is None and r[0][-1][0]>=T,'lives to %g'%T)
R=(1,2,4)
def allthree(t,s,rest):
    x={r:load(t,r,s,rest) for r in R}
    if None in x.values(): print('---- missing or broken',t,s,rest,[r for r in R if x[r] is None]); return None
    return x
print('== 1 robust stability')
paper={0:{1:9.88e-10,2:2.58e-10,4:6.64e-11},1:{1:1.10e-9,2:2.89e-10,4:7.33e-11}}
for s in ('z4c','ccz4'):
    for k in (0,1):
        x=allthree('robust-stability',s,'0_%d_0.1_10_specified_0.02'%k)
        if not x: continue
        e={r:med(x[r],9.5,10,'linf') for r in R}
        for r in R:
            if s=='ccz4': le('1a','%s kappa %d rho %d L_inf at T 9.5-10'%(s,k,r),e[r],2*paper[k][r])
            else: info('1a','%s kappa %d rho %d L_inf at T 9.5-10 (no mark)'%(s,k,r),'%.3g'%e[r])
            e1=med(x[r],1,1.5,'linf'); le('1c','%s kappa %d rho %d E(10)/E(1)'%(s,k,r),e[r]/e1,2.6 if k else 1.5)
        for a,b in ((1,2),(2,4)): band('1b','%s kappa %d E(rho %d)/E(rho %d)'%(s,k,a,b),e[a]/e[b],2.5,7)
    x=allthree('robust-stability',s,'0_0_0.5_1000_specified')
    if x:
        for r in R: alive('1d','%s undamped rho %d'%(s,r),x[r]); le('1d','%s undamped rho %d E(1000)/E(500)'%(s,r),at(x[r],1000,'linf')/at(x[r],500,'linf'),3)
x=allthree('robust-stability','z4c','0.02_0.02_0.5_1000_puncture-ch')
if x:
    for r in R: alive('1d','z4c puncture rho %d'%r,x[r]); le('1d','z4c puncture rho %d H2(1000)/H2(10)'%r,at(x[r],1000,'H2')/at(x[r],10,'H2'),1)
print('== 2 linear wave'); k=2*pi
for s,off in (('z4c',1.0),('ccz4',1.9)):
    for full in ('_full',''):
        for r in R:
            x=load('linear-wave',r,s,'0.8_1_0.25_1000_specified'+full)
            if not x: print('---- missing or broken',s,r,full); continue
            h=.02/r; ph=k*1000*(k*h)**4*(1/180+.25**4/120); am=-math.expm1(-1000*(.8*(2*math.sin(k*h/2))**6/(64*h)+k*(k*h)**5*.25**5/144))
            n='%s rho %d%s'%(s,r,' (solver rhs)' if full else ' (line rhs)')
            if full:
                mark('2a',n+' |phase - theory|',abs(at(x,1000,'phase')+ph),abs(at(x,1000,'phase')+ph)<=.05*ph+5e-5,'<= %.3g (phase %.4g, theory %.4g)'%(.05*ph+5e-5,at(x,1000,'phase'),-ph))
                mark('2b',n+' |loss - theory|',abs(at(x,1000,'dF1')-am),abs(at(x,1000,'dF1')-am)<=.05*am+5e-5,'<= %.3g (loss %.4g, theory %.4g)'%(.05*am+5e-5,at(x,1000,'dF1'),am))
                le('2c',n+' offset/A',at(x,1000,'F0'),off)
            else: info('2',n+' phase, loss, offset','%.4g %.4g %.3g'%(at(x,1000,'phase'),at(x,1000,'dF1'),at(x,1000,'F0')))
W='1_1_0.25_1000_specified'; P='0.02_0_0.25_1000_puncture-ch'
def puncture(row,t):
    x=allthree(t,'z4c',P)
    if not x: return
    for r in R:
        alive(row,'z4c puncture rho %d'%r,x[r])
        a0=at(x[r],0,'amax')-at(x[r],0,'amin'); 
        q=(at(x[r],1000,'amax')-at(x[r],1000,'amin'))/a0
        if row in('3d','4c'): le(row,'z4c puncture rho %d lapse variation(1000)/(0)'%r,q,.1)
        else: info(row,'z4c puncture rho %d lapse variation(1000)/(0)'%r,'%.2g (no mark; %s)'%(q,'as in row 3, where the mark is 0.1' if row=='5c' else 'the lapse has collapsed'))
        info(row,'   L_inf g_xx - exact at 1000 (other gauge), mean g_xx - 1','%.3g %.3g'%(at(x[r],1000,'linf'),at(x[r],1000,'F0')))
print('== 3 gauge wave 0.01')
for s in ('z4c','ccz4'):
    x=allthree('gauge-wave-0.01',s,W)
    if x:
        for r in R: alive('3a','%s rho %d'%(s,r),x[r],limit=1); info('3','%s rho %d phase(1000), L_inf'%(s,r),'%.4g %.3g'%(at(x[r],1000,'phase'),at(x[r],1000,'linf')))
        if s=='ccz4':
            le('3b','ccz4 rho 4 phase(1000)',at(x[4],1000,'phase'),.091); le('3b','ccz4 rho 2 phase(1000)',at(x[2],1000,'phase'),1.46)
            band('3b','ccz4 order of the phase',order(at(x[2],1000,'phase'),at(x[4],1000,'phase')))
        else: band('3c','z4c order of L_inf g_xx at 50',order(at(x[2],50,'linf'),at(x[4],50,'linf')))
puncture('3d','gauge-wave-0.01')
print('== 4 gauge wave 0.1')
x=allthree('gauge-wave-0.1','ccz4',W)
if x:
    for r in R: alive('4a','ccz4 rho %d'%r,x[r],limit=1); info('4','ccz4 rho %d L_inf g_xx, g_tt at 1000'%r,'%.3g %.3g'%(at(x[r],1000,'linf'),at(x[r],1000,'tt')))
    le('4a','ccz4 rho 2 phase(200)',at(x[2],200,'phase'),2*.580); le('4a','ccz4 rho 4 phase(200)',at(x[4],200,'phase'),2*.037); le('4a','ccz4 rho 4 phase(1000)',at(x[4],1000,'phase'),2*4.54)
    for r,p,q in ((2,6.69e-3,7.33e-3),(4,4.33e-4,4.6e-4)): le('4a','ccz4 rho %d dF1(300)'%r,at(x[r],300,'dF1'),2*p); le('4a','ccz4 rho %d L_inf g_tt(100)'%r,at(x[r],100,'tt'),2*q)
    band('4a','ccz4 order phase(200)',order(at(x[2],200,'phase'),at(x[4],200,'phase'))); band('4a','ccz4 order dF1(300)',order(at(x[2],300,'dF1'),at(x[4],300,'dF1')))
x=allthree('gauge-wave-0.1','z4c',W)
if x:
    for r,l in ((1,145),(2,190),(4,300)):
        e=end(x[r],1,'tt'); mark('4b','z4c rho %d end (non-finite or L_inf g_tt > 1)'%r,'none' if e is None else '%g'%e,e is None or e>=l,'>= %g'%l); info('4','z4c rho %d phase, L_inf g_xx, g_tt at 1000'%r,'%.3g %.3g %.3g'%(at(x[r],1000,'phase'),at(x[r],1000,'linf'),at(x[r],1000,'tt')))
    le('4b','z4c rho 2 L_inf g_tt(50)',at(x[2],50,'tt'),2*1.54e-2); le('4b','z4c rho 4 L_inf g_tt(50)',at(x[4],50,'tt'),2*1.02e-3); le('4b','z4c rho 4 L_inf g_tt(100)',at(x[4],100,'tt'),2*9.82e-3)
    band('4b','z4c order L_inf g_tt(50)',order(at(x[2],50,'tt'),at(x[4],50,'tt')))
puncture('4c','gauge-wave-0.1')
print('== 5 shifted gauge wave 0.01')
x=allthree('shifted-gauge-wave-0.01','ccz4',W)
if x:
    for r in R: alive('5a','ccz4 rho %d'%r,x[r],limit=1)
    le('5a','ccz4 rho 2 phase(900)',at(x[2],900,'phase'),.125); le('5a','ccz4 rho 4 phase(900)',at(x[4],900,'phase'),.0078); le('5a','ccz4 rho 4 dF1(900)',at(x[4],900,'dF1'),1.7e-4)
def shz(row,A):
    x=allthree('shifted-gauge-wave-'+A,'z4c',W)
    if x:
        for r in R: e=end(x[r],1); info(row,'z4c rho %d end (no mark); L_inf g_xx last'%r,'%s %.3g'%('none' if e is None else '%g'%e,x[r][0][-1][C['linf']]))
        band(row,'z4c order L_inf g_xx(10)',order(at(x[2],10,'linf'),at(x[4],10,'linf')))
shz('5b','0.01'); puncture('5c','shifted-gauge-wave-0.01')
print('== 6 shifted gauge wave 0.1')
x=allthree('shifted-gauge-wave-0.1','ccz4',W)
if x:
    for r in R: alive('6a','ccz4 rho %d'%r,x[r],limit=1); info('6','ccz4 rho %d phase, dF1, L_inf at 1000'%r,'%.3g %.3g %.3g'%(at(x[r],1000,'phase'),at(x[r],1000,'dF1'),at(x[r],1000,'linf')))
    le('6a','ccz4 rho 2 phase(300)',at(x[2],300,'phase'),.53); le('6a','ccz4 rho 4 phase(900)',at(x[4],900,'phase'),.77)
    for r,T,l in ((2,300,3.02e-2),(4,300,1.78e-3),(4,900,1.62e-2)): le('6a','ccz4 rho %d dF1(%d)'%(r,T),at(x[r],T,'dF1'),l)
    band('6a','ccz4 order dF1(300)',order(at(x[2],300,'dF1'),at(x[4],300,'dF1')))
shz('6b','0.1'); puncture('6c','shifted-gauge-wave-0.1')
print('== 7 Gowdy expanding (t = T + 1)')
tab={'ccz4':{(5,2):6.32e-3,(5,4):3.88e-4,(10,2):2.96,(10,4):.231},'z4c':{(5,2):9.22e-3,(5,4):5.67e-4,(10,2):8.95,(10,4):.628}}
for rest,dec in (('0.05_1_0.25_45_algebraic',True),('0.05_1_0.25_1000_specified',False)):
    for s in ('z4c','ccz4'):
        x=allthree('gowdy-expanding',s,rest)
        if not x: continue
        n='%s %s '%(s,'algebraic' if dec else 'exact lapse (not deciding)')
        for r,l in zip(R,(18,23,24) if s=='z4c' else (36,23,25)):
            e=end(x[r],1,'rel'); (mark if dec else lambda a,b,c,d,f: info(a,b,c+(' (would pass)' if d else ' (would fail)')))('7c',n+'rho %d end at t'%r,'none' if e is None else '%g'%(e+1),e is None or e+1>=l,'>= %d'%l)
        for (t,r),v in tab[s].items():
            y=at(x[r],t-1,'linf')
            if dec: le('7a',n+'rho %d L_inf g_xx(t = %d)'%(r,t),y,2*v)
            else: info('7a',n+'rho %d L_inf g_xx(t = %d)'%(r,t),'%.3g (limit %.3g)'%(y,2*v))
        o=order(at(x[2],4,'linf'),at(x[4],4,'linf')); band('7b',n+'order at t = 5',o) if dec else info('7b',n+'order at t = 5','%.2f'%o)
print('== 8 Gowdy collapsing')
tab={'ccz4':((4.97e-3,3.40e-4,2.19e-5),(.115,7.66e-3,4.91e-4)),'z4c':((3.15e-3,1.96e-4,1.25e-5),(.111,6.23e-3,3.64e-4))}
for s in ('z4c','ccz4'):
    x=allthree('gowdy-collapsing',s,'0.05_1_0.25_1000_specified')
    if not x: continue
    late={r:max(v[C['linf']] for v in x[r][0] if v[0]>909.8) for r in R}
    for i,r in enumerate(R):
        alive('8a','%s rho %d'%(s,r),x[r]); le('8b','%s rho %d late maximum of L_inf g_xx'%(s,r),late[r],2*tab[s][0][i]); le('8b','%s rho %d maximum of L_inf g_xx'%(s,r),max(v[C['linf']] for v in x[r][0]),2*tab[s][1][i])
        info('8','%s rho %d late maximum of H_inf (no mark)'%(s,r),'%.3g'%max(v[C['Hinf']] for v in x[r][0] if v[0]>909.8))
    band('8c','%s order late maximum'%s,order(late[2],late[4]))
missing=MARKS-N['ok']-N['fail']
print('marks: %d pass, %d fail, %d missing, of %d'%(N['ok'],N['fail'],missing,MARKS))
sys.exit(0 if N['ok']==MARKS and not N['fail'] and not missing else 1)
