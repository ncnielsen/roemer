import os,time,h5py,numerical_relativity as nr
t=open('gpu.toml').read(); p=nr.run('gpu.toml',out='g2'); a=nr.load(p).attrs
print('module returned',p,'| attributes:',sorted(a)); print('says gpu in its run file:', 'kind = "gpu"' in a['run_file'], '| any attribute that names the device used:', [k for k in a if 'dev' in k or 'cpu' in str(a[k])[:40].lower()])
A=open('flat.toml').read(); B=A.replace('t_end = 0.25','t_end = 0.5')
p1=nr.run(text=A,out='t'); n1=len(nr.load(p1).series['constraints']['t']); p2=nr.run(text=B,out='t'); print('text= twice:',p1==p2,p1,'rows',n1,'then',len(nr.load(p1).series['constraints']['t']))
p=nr.run('flat.toml',out='o2'); m=os.stat(p).st_mtime_ns; time.sleep(0.05); nr.run('flat.toml',out='o2'); print('a completed run is computed again:', os.stat(p).st_mtime_ns!=m)
if os.path.exists('w.txt') and os.environ.get('WF'):
    w=nr.waves(os.environ['WF'],mass=1.0); print('module waves:',w.e_rad_inf,w.j_z_inf,list(w.e_rad)[:3])
