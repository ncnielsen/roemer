import sys, math
def fit(xs, ys):
    n=len(xs); mx=sum(xs)/n; my=sum(ys)/n
    sxx=sum((x-mx)**2 for x in xs); sxy=sum((x-mx)*(y-my) for x,y in zip(xs,ys))
    return sxy/sxx
for f in sys.argv[1:]:
    rows=[list(map(float,l.split(','))) for l in open(f).read().split('\n')[1:] if l.strip()]
    t=[r[0] for r in rows]; E=[r[1] for r in rows]; J=[r[2] for r in rows]
    wE=fit(t,[math.log(e) for e in E])/2; wJ=fit(t,[math.log(j) for j in J])/2
    ph=[math.atan2(r[5],r[4]) for r in rows]; u=[ph[0]]
    for p in ph[1:]:
        d=p-u[-1]; d-=2*math.pi*round(d/(2*math.pi)); u.append(u[-1]+d)
    wR=abs(fit(t,u))
    amp=[math.log(math.hypot(r[4],r[5])) for r in rows]; wA=fit(t,amp)
    win=[]
    for a in range(0,400,50):
        s=[(x,math.log(e)) for x,e in zip(t,E) if a<=x<=a+50]
        win.append(fit([p[0] for p in s],[p[1] for p in s])/2)
    D=2.36943e-4; DR=0.35920565
    print(f"{f}: w_I(E) {wE:.4e} ({(wE/D-1)*100:+.2f} %), w_I(J) {wJ:.4e} ({(wJ/D-1)*100:+.2f} %), w_I(amplitude) {wA:.4e}, w_R {wR:.6f} ({(wR/DR-1)*100:+.4f} %), J*w_R/E end {J[-1]*wR/E[-1]:.4f}")
    print("  50M windows w_I(E):", " ".join(f"{w:.3e}" for w in win))
