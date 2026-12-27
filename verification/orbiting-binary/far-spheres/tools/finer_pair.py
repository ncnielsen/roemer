"""Mode by mode: each code against its own finer run, and the two codes against each other. finer_pair.py, run in ~/runs/far_spheres/other_way (PLAN.md, section 13)"""
import h5py,numpy as np,os
M=[(2,2),(2,0),(3,3),(4,4),(4,3),(4,0),(3,2),(4,2)]
def load(d,n):
    if n[0]=="T":
        with h5py.File(f"{d}/{n}/CharacteristicExtractReduction.h5") as f:
            g=f[next(k for k in f if k.startswith("Spectre"))]; a={q:g[k][:] for q,k in(("news","News"),("strain","Strain"))}
        return a["news"][:,0],{(q,l,m):a[q][:,1+2*(l*l+l+m)]+1j*a[q][:,2+2*(l*l+l+m)] for q in a for l,m in M}
    with h5py.File(f"{d}/{n}.h5") as f: return f["news"]["u"][:],{(q,l,m):f[q][f"l{l}m{m}_re"][:]+1j*f[q][f"l{l}m{m}_im"][:] for q in("news","strain") for l,m in M}
for d in("r70","r50"):
    g=np.arange(20,298,.2);o={}
    for n in("ours","ours-fine","T1","T2"):
        t,x=load(d,n);o[n]={k:np.interp(g,t,y.real)+1j*np.interp(g,t,y.imag) for k,y in x.items()}
    for q in("news","strain"):
        top=abs(o["ours-fine"][q,2,2]).max();print(d,q,"  mode: ours own | theirs own | coarse apart | fine apart | size ours-fine, T2")
        for l,m in M:
            f=lambda a,b:abs(o[a][q,l,m]-o[b][q,l,m]).max()/top
            print(f"  ({l},{m}) {f('ours','ours-fine'):.1e} {f('T1','T2'):.1e} {f('ours','T1'):.1e} {f('ours-fine','T2'):.1e}  {abs(o['ours-fine'][q,l,m]).max()/top:.3f} {abs(o['T2'][q,l,m]).max()/top:.3f}")
    for n in o: h=o[n]["strain",2,0].real; print(d,n,"h20 growth",round(h[-100:].mean()-h[0],4), "h40",round(o[n]["strain",4,0].real[-100:].mean()-o[n]["strain",4,0].real[0],4))
