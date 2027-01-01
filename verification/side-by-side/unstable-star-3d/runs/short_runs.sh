#!/bin/bash
# unstable-star-3d/LISTS.md, section 6: runs 1 and 2 at 0.25 to t = 300; if run 1 carries it (gap closed >= 0.8), the pair to t = 900.
cd ~/runs/star_coupling; R=~/git/suite-targets/main018/release/roemer; export HDF5_USE_FILE_LOCKING=FALSE; P="$HOME/runs/films/venv/bin/python -B"
until grep -q END7 ~/runs/scalar06_four/status && [ -z "$(nvidia-smi --query-compute-apps=pid --format=csv,noheader)" ]; do sleep 20; done
one() { echo "$1 start $(date '+%F %T')" >> status; taskset -c 6,7,22,23 $R run --out out_$1 $1.toml > $1.log 2>&1; echo "$1 exit $? $(date '+%F %T')" >> status; }
cat > height.py <<'P'
import h5py,sys,numpy as np
f=h5py.File(sys.argv[1]); g=f["fluid"]; t=g["t"][:]; r=g["rho_max" if "rho_max" in g else "rho_c"][:]; r=r/r[0]
k=next((i for i in range(2,len(r)-2) if t[i]>60 and r[i]==max(r[max(0,i-10):i+11]) and r[i]-min(r[:i])>0.02),None)
m=g[[n for n in ("rest_mass","baryon_mass","mass") if n in g][0]][:]
if k is None: print("no maximum"); sys.exit()
a,b,c=r[k-1:k+2]; top=b-(a-c)**2/(8*(a-2*b+c)); print(f"{top:.4f} at t = {t[k]:.1f}; gap closed {(top-0.346)/0.093:.2f}; rest mass at 300: {100*(np.interp(300,t,m)/m[0]-1):+.3f} %; half density at t = {t[np.argmax(r<0.5)]:.0f}")
P
one h025_fourth; $P height.py out_h025_fourth/h025_fourth.h5 >> status 2>&1
one h025_pfloor; $P height.py out_h025_pfloor/h025_pfloor.h5 >> status 2>&1
echo END8 >> status
if grep -A3 "h025_fourth exit 0" status | head -2 | grep -qE "gap closed (0\.[89]|1\.)"; then one h020_fourth; one h025_fourth900; fi; echo END9 >> status
