import sys, numpy as np, pickle, time
from stars import *
# families: python3 family.py proca|SIGMA_1307  cmax  out.pkl  [coarse]
kind,cmax,out=sys.argv[1],float(sys.argv[2]),sys.argv[3]
opt=COARSE if len(sys.argv)>4 else FINE
eq=Proca() if kind=="proca" else Scalar("solitonic",float(kind))
st=start(eq,opt); t0=time.time()
def lg(s,k=[0]):
    k[0]+=1
    if k[0]%10==0: print("%5d t=%.0f c %.8g w %.8f M %.8f Q %.8f lapse %.3g nel %d"%(k[0],time.time()-t0,s.c,s.w,s.M,s.Q(),np.exp(s.L0),len(s.x)),flush=True)
down=follow(st,-1,opt=opt,log=lg,stop=lambda s:s.w>0.9965)
up=follow(st,1,opt=opt,log=lg,stop=lambda s:s.c>cmax)
fam=down[::-1]+up[1:]
pickle.dump([(s.x,s.Y,s.w,s.n) for s in fam],open(out,"wb")); print("done",len(fam),time.time()-t0)
