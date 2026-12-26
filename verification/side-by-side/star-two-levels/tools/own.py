# own.py OURS_AXIS_FOLDER_PARENT THEIR_RUNS_FOLDER: added after the reading by section 8: when the difference in chi stays above +limit, and each code's own change
import sys,numpy as np
S=sys.argv[1]; R=sys.argv[2]; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__))); import fronts as F
for h in(.75,.5):
    th=F.theirs(f'{R}/map_wenoz_{h:g}',h)
    for w in('from_points','mean'):
        o=F.ours(f'{S}/axis/rest_wenoz_{h:g}_{w}.axis',h)
        t,x,d=F.differ(o,th,'chi'); lim=.1*abs(d[(t>=24)&(t<=36),0]).max()
        i=[int(np.argmin(abs(x-c))) for c in range(0,23,2)]; i=sorted(set(i))
        print(h,w,'chi: first time the difference stays above +limit',f'{lim:.1e}'); print('  x  ',*(f'{x[k]:6.2f}' for k in i))
        st=[]
        for k in i:
            above=d[:,k]>lim; n=len(t)
            while n and above[n-1]: n-=1
            st.append(t[n] if n<len(t) else np.nan)
        print('  t  ',*(f'{q:6.2f}' for q in st))
        for name,(T,A) in(('ours',o),('theirs',th)):
            X,D,_=A['chi']
            for c in(0,8,14,20): k=int(np.argmin(abs(X-c))); print(f'   {name:6} own change of chi at x={X[k]:5.2f}, 1e-4:',' '.join(f'{T0}:{1e4*np.interp(T0,T,D[:,k]):+.1f}' for T0 in(3,6,10,15,20,25,30,35,40)))
