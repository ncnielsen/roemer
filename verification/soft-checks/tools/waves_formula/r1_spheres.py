from waves_common import *
MR,JR=(.03436,.03576),(.2257,.2383)
print('marks E',MR,'J',JR)
for run in ('binary_r1','binary_r1m','binary_r1f','binary_r1_wide','binary_r1_bssn','binary_r1f_bssn'):
    T,d=load(R+run+'.h5'); print('==',run)
    ct=lambda r:(1+M/2/r)**4
    for cut in (None,45.):
        out=[]
        for tet in (0,1):
            for o in (1,2):
                for r in (30,40,50):
                    X={}
                    for l,m in modes:
                        x=A(r)*d[r,l,m]/(ct(r) if tet else 1)
                        if cut:
                            z=np.clip((T-star(r)-cut+10)/10,0,1);x=x*.5*(1-np.cos(np.pi*z))
                        X[l,m]=nak(x,r,l,1.,.0659,o)
                    out.append('%.5f/%.4f'%EJ(X,1.,.0659))
        print(cut,'coord tetrad o1',out[:3],'o2',out[3:6]);print('     orthonormal o1',out[6:9],'o2',out[9:])
        # poly extrapolation of raw / of corrected data
        u=T-star(50);u=u[u>=-star(30)]
        for nm,g in (('raw',lambda x,r,l:x),('orthonormal+f',lambda x,r,l:x/ct(r)*(1-2*M/A(r))),('orthonormal+nak2',lambda x,r,l:nak(x/ct(r),r,l,1.,.0659,2))):
            P={k:fou(g(A(k[0])*v,k[0],k[1]),u+star(k[0])) for k,v in d.items()}
            s=[]
            for o in (0,1,2):
                V=np.vander([1/A(r) for r in (30,40,50)],o+1,increasing=True)
                X={(l,m):np.linalg.lstsq(V,np.array([P[r,l,m] for r in (30,40,50)]),rcond=None)[0][0] for l,m in modes}
                if cut: X={k:x*.5*(1-np.cos(np.pi*np.clip((u-cut+10)/10,0,1))) for k,x in X.items()}
                s.append('o%d %.5f/%.4f'%(o,*EJ(X,1.,.0659)))
            print('     poly fit of',nm,s)
