S=<SCRATCH>; A=$S/areas/tools; W=$S/work/roemer; R=$A/bin/roemer; export RAYON_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=$S/areas/analysis/pypkg:$S/areas/analysis/py
rm -rf $A/cli; mkdir -p $A/cli; cd $A/cli
printf 'format = 3\n[grid]\nspacing = 0.5\npoints = 13\n[initial_data]\nkind = "flat"\n[evolution]\nt_end = 0.25\n[[observe]]\nkind = "constraints"\nevery = 0.125\n' > flat.toml
echo "== waves --out on its own input"
for f in $(cd $W; git ls-files | grep '\.h5$'); do [ $(stat -c %s $W/$f) -lt 9000000 ] || continue; if timeout 60 $R waves $W/$f --mass 1 > w.txt 2>&1; then echo "$f, $(stat -c %s $W/$f) bytes"; cp $W/$f in.h5; break; fi; done
head -c 700 w.txt; [ -f in.h5 ] && { $R waves in.h5 --mass 1 --out in.h5 | tail -1; echo "exit $?"; ls -l in.h5 | awk '{print $5" bytes now"}'; head -c 60 in.h5; echo; $R waves in.h5 --mass 1 2>&1 | head -2; }
echo "== upgrade, the writing cut short"; { echo "format = 2"; for i in $(seq 40); do echo "# a note of mine on this run, line $i, that stands nowhere else"; done; tail -n +2 flat.toml; } > two.toml; wc -c two.toml; cp two.toml keep.toml; (ulimit -f 1; $R upgrade two.toml); echo "exit $?"; wc -c two.toml; $R upgrade keep.toml; tail -c 30 two.toml
echo; echo "== testbed twice with other settings, one folder"; for k in 0 0.3; do timeout 60 $R testbed linear-wave --rho 1 --t-end 1 --ko $k --out tb 2>&1 | grep -i "==\|replac\|exist" | cut -c1-200; ls tb; md5sum tb/*.csv | cut -c1-12; done
echo "== a name that is not UTF-8"; cp flat.toml $'b\xff.toml'; $R check $'b\xff.toml' 2>&1 | head -3; echo "exit ${PIPESTATUS[0]}"
echo "== the gpu file, program and module"; { cat flat.toml; printf '[device]\nkind = "gpu"\n'; } > gpu.toml; $R run --out g1 gpu.toml 2>&1 | tail -2 | cut -c1-250; echo "exit ${PIPESTATUS[0]}"
cat > py.py <<'P'
import os,time,h5py,numerical_relativity as nr
t=open('gpu.toml').read(); p=nr.run('gpu.toml',out='g2'); a=nr.load(p).attrs
print('module returned',p,'| attributes:',sorted(a)); print('says gpu in its run file:', 'kind = "gpu"' in a['run_file'], '| any attribute that names the device used:', [k for k in a if 'dev' in k or 'cpu' in str(a[k])[:40].lower()])
A=open('flat.toml').read(); B=A.replace('t_end = 0.25','t_end = 0.5')
p1=nr.run(text=A,out='t'); n1=len(nr.load(p1).series['constraints']['t']); p2=nr.run(text=B,out='t'); print('text= twice:',p1==p2,p1,'rows',n1,'then',len(nr.load(p1).series['constraints']['t']))
p=nr.run('flat.toml',out='o2'); m=os.stat(p).st_mtime_ns; time.sleep(0.05); nr.run('flat.toml',out='o2'); print('a completed run is computed again:', os.stat(p).st_mtime_ns!=m)
if os.path.exists('w.txt') and os.environ.get('WF'):
    w=nr.waves(os.environ['WF'],mass=1.0); print('module waves:',w.e_rad_inf,w.j_z_inf,list(w.e_rad)[:3])
P
WF=$( [ -f in.h5 ] && head -1 /dev/null; cd $W; for f in $(git ls-files | grep '\.h5$'); do [ $(stat -c %s $f) -lt 9000000 ] && timeout 60 $R waves $f --mass 1 >/dev/null 2>&1 && { echo $W/$f; break; }; done) python3 py.py 2>&1 | cut -c1-420
$R run --out o1 flat.toml >/dev/null 2>&1; echo "program against module:"; $R cluster compare o1 o2 | head -2
