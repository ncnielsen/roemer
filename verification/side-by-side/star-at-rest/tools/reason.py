import sys,os,numpy as np
D=os.path.expanduser('~/runs/side_by_side/star/'); sys.path.insert(0,D+'tools')
import compare as c
def cen(f,m):
    a=np.memmap(f,'<f8','r'); row=1+8*m**3; q={round(float(a[r*row]),6):np.array(a[r*row+1:r*row+9]) for r in range(len(a)//row)}
    return q[0.0],q[20.0]
for gate,runs in (('gate',['gate','G1','G2','G3','G4']),('gate-fixed',['gate-fixed','G1-fixed'])):
    t,g=c.theirs(D+'runs/'+gate,48,0.5); A,B=g(0.0)[0],g(20.0)[0]
    r0,r1,a1=A[0,0,0,0],B[0,0,0,0],B[5,0,0,0]; print(gate,'theirs rho change %.4e'%(r1/r0-1))
    for n in runs:
        f=D+('runs/%s/ours.snap'%n if n.startswith('gate') else 'reason/%s.snap'%n)
        try: x,y=cen(f,96 if n in('G3','G4') else 48)
        except Exception as e: print(n,'not ready',repr(e)[:60]); continue
        dr=abs(y[0]/r1-1); dc=abs((y[0]/x[0]-1)/(r1/r0-1)-1); dl=abs(y[5]/a1-1)
        print(f'{n:11s} rho {100*dr:.4f} % (0.05)  change {100*dc:.1f} % (20)  lapse {100*dl:.5f} % (0.01)  inside: {dr<=5e-4 and dc<=.2 and dl<=1e-4}   own change {y[0]/x[0]-1:.4e}')
