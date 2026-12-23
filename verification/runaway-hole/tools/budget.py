import sys,numpy as np
from dd import load
# columns: 70 + shell*12 + (0:M,3:KO,6:lopsided,9:all)
for r in sys.argv[1:]:
    d=load(r); print(r,'t | dP/dt(1.4) size | per shell cumul. to r=.25 .5 .75 1 1.4: force of KO, lopsided, all along the motion (cos)')
    for j in range(4,len(d)-4,4):
        t=d[j,0]; v=d[j+4,1:4]-d[j-4,1:4]; e=v/np.linalg.norm(v)
        dP=(d[j+4,40:43]-d[j-4,40:43])/(d[j+4,0]-d[j-4,0])
        B=d[j,70:].reshape(5,12).cumsum(0)
        f=lambda k:' '.join('%8.4f(%5.2f)'%(B[s,k:k+3]@e, B[s,k:k+3]@e/ (np.linalg.norm(B[s,k:k+3])+1e-300)) for s in range(5))
        print('%5.1f v %.4f P %.4f dP %.4f |KO %s |UP %s |ALL %s'%(t,np.linalg.norm(v)/(d[j+4,0]-d[j-4,0]),d[j,40:43]@e,dP@e,f(3),f(6),f(9)))
