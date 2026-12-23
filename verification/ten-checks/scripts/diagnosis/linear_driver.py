"""Linear theory of 1+log slicing and the driver (coefficient 1, eta) on the gauge wave: mode e^{ikx}; a = alpha-1, K, g = gamma_xx-1, b = shift.
a' = -2K, K' = k^2 a, g' = -2K + 2ik b, b' = (2/3) ik g - eta b;  gtyy - 1 = -g/3"""
import numpy as np,sys
def run(A,eta,ts,shift=True):
    k=2*np.pi; i=1j
    M=np.array([[0,-2,0,0],[k*k,0,0,0],[0,-2,0,2*i*k],[0,0,2/3*i*k if shift else 0,-eta]],complex)
    w,V=np.linalg.eig(M)
    # H = 1 + A sin k(x-t): fields = Re(c e^{ikx}), sin -> -i ; K = pi A cos k x
    u0=np.array([-i*A/2,np.pi*A,-i*A,0]); c=np.linalg.solve(V,u0)
    return w,[(V@(c*np.exp(w*t))) for t in ts]
if __name__=='__main__':
    for eta in (2,0,8): 
        w,_=run(.01,eta,[0]); print('eta',eta,'growth rates',np.round(w,4))
    for A in (.01,.1):
        for t,u in zip((0,2,6,14,60,1000),run(A,2,(0,2,6,14,60,1000))[1]): print(A,t,'max|alpha-1| %.5f  max|gtyy-1| %.5f'%(abs(u[0]),abs(u[2])/3))
