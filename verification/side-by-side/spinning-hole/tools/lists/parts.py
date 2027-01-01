"""The shift term and the dissipation on the exact hole, beside the truncation error. For ../../LISTS.md."""
import os
src=open(os.path.join(os.path.dirname(os.path.abspath(__file__)),"resid.py")).read().split('print("check')[0]; exec(src)
w6=[1,-6,15,-20,15,-6,1]
def beta(x):
    g=met(x); gi=np.linalg.inv(g); return -gi[:,0,1:]/gi[:,0,:1]
for h in(.2,4/30,.1):
    for r0,r1 in((1.7,2.1),(2.1,4)):
        x=pts(r0,r1,400); b=beta(x); S=D=0
        for i in range(3):
            d6=sum(w*met(x+(k-3)*h*E3[i]) for k,w in enumerate(w6)); S=S+(b[:,i]**2)[:,None,None]*d6/(12*h*h); D=D+.1*d6/(64*h)
        print(f"h={h:.3f} r {r0}-{r1}: dtQ alone {nrm(rhs(x,h)[0]):.1e}, shift term in dtQ {nrm(S):.1e}, sum {nrm(rhs(x,h)[0]+S):.1e}, dissipation in dtpsi {nrm(D):.1e}")
