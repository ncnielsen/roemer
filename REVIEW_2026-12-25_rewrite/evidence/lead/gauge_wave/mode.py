"""Check 8 (gauge wave, 1000 crossings, generalized harmonic): what is the error?  Only the two stored norms are used.
The metric is g_xx = H = 1 - A sin(2 pi (x - t)). Two candidates:
  a factor that is the same everywhere, g_xx = (1 + e) H:  largest error e (1 + A), root mean square e sqrt(1 + A^2/2), ratio (1 + A)/sqrt(1 + A^2/2)
  a wave out of step by an angle:                           ratio sqrt(2)
The factor grows as exp(lambda t) in the solution that Babiuc et al. describe; then log(1 + e) is lambda t, and lambda falls as h^4."""
import numpy as np
for A in (0.1,0.01):
    want=(1+A)/np.sqrt(1+A*A/2); L={}
    print(f'A = {A}: ratio of the norms for a common factor {want:.4f}, for a wave out of step 1.4142')
    for r in (1,2,4):
        d=np.genfromtxt(f'check8_a{A}_rho{r}.csv',delimiter=',',names=True); t=d['t'][1:]; q=(d['linf_gxx']/d['l2_gxx'])[1:] if 0 else d['linf_gxx'][1:]/d['l2_gxx'][1:]
        e=d['l2_gxx']/np.sqrt(1+A*A/2); f=np.log1p(e); L[r]=f; g=np.interp([100,250,500,1000],d['t'],f)
        m=d['t']>=100; p=np.polyfit(np.log(d['t'][m]),np.log(f[m]),1)[0]
        print(f'  rho = {r}: ratio at t = 100, 500, 1000: '+' '.join('%.4f'%np.interp(T,t,q) for T in (100,500,1000))+'   log of the factor at 100, 250, 500, 1000: '+' '.join('%.3e'%x for x in g)+f'   grows as t^{p:.2f}')
    d=np.genfromtxt(f'check8_a{A}_rho1.csv',delimiter=',',names=True)['t']
    for T in (100,500,1000):
        i=np.argmin(abs(d-T)); print(f'  order of the log of the factor at t = {T}: {np.log2(L[1][i]/L[2][i]):.2f} {np.log2(L[2][i]/L[4][i]):.2f}')
