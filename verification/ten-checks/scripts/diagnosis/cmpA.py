import glob,sys
ref={}
for l in open(sys.argv[2]):
    if l[0]=='#': continue
    q=l.split(); ref[float(q[0])]=(float(q[1]),float(q[2]))
for f in sorted(glob.glob(sys.argv[1])):
    print(f[4:-4]); 
    for l in open(f):
        if l[0] in 'TP': continue
        if l[0]=='#': print('   ',l.strip()); continue
        q=[float(v) for v in l.split(',')]
        if q[0] in ref and (q[0]%float(sys.argv[3])==0):
            a=ref[q[0]]; print('  T %5g alpha %.6f %.6f  minus exact %9.2e %9.2e  gtyy %.4f %.4f K %.1e Theta %.1e Z %.1e'%(q[0],q[3],q[4],q[3]-a[0],q[4]-a[1],q[5],q[6],q[7],q[10],q[11]))
