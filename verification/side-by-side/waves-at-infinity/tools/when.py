"""Not judged: when, and between which runs, the news and strain of compare.py part. when.py FOLDER"""
import sys,os,runpy,io,contextlib
folder=os.path.abspath(sys.argv[1]); here=os.path.dirname(os.path.abspath(__file__)); sys.argv=['compare.py','.']; os.chdir(folder)
with contextlib.redirect_stdout(io.StringIO()): g=runpy.run_path(here+'/compare.py')
on,G,M=g['on'],g['g'],g['MODES']; import numpy as np
top={q:abs(on['ours'][q,2,2]).max() for q in ('news','strain')}
print('peak news time',G[abs(on['ours']['news',2,2]).argmax()],top)
for a,b in (('ours','ours-fine'),('T1','T2'),('ours','T1'),('ours-fine','T2'),('ours','T2'),('ours-fine','T1')):
    d=np.stack([abs(on[a]['news',*k]-on[b]['news',*k]) for k in M])/top['news']; mx=d.max(0)
    f=[float(G[np.argmax(mx>q)]) if (mx>q).any() else None for q in (1e-5,1e-4,1e-3,1e-2)]
    s=np.stack([abs(on[a]['strain',*k]-on[b]['strain',*k]) for k in M])/top['strain']
    print(f'{a:9} {b:9} news passes 1e-5,-4,-3,-2 at',f,' by t=50,100,150,200,250,300: news',*['%.0e'%mx[G<=t].max() for t in (50,100,150,200,250,300)],'strain',*['%.0e'%s.max(0)[G<=t].max() for t in (50,100,150,200,250,300)], 'strain(2,2)',*['%.0e'%s[M.index((2,2))][G<=t].max() for t in (100,200,250,300)])
for n in on: print(n,'l4m0 news at 100,200,250,280,300,318',*['%.1e'%abs(np.interp(t,G,on[n]['news',4,0].real)) for t in (100,200,250,280,300,318)])
