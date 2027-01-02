import h5py,numpy as np,glob,os,sys
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from multiprocessing import Pool
B=os.path.expanduser("~/runs/side_by_side/fuka_hole/"); S={"today":B+"ours/out/R2","new":B+"late/out_R16/R16"}
L=24.0; out=os.path.expanduser("~/runs/films/joins"); os.makedirs(out,exist_ok=True)
T=h5py.File(S["new"]+".h5")["fields/t"][:]; T2=h5py.File(S["today"]+".h5")["fields/t"][:]
H={k:(lambda c:(c["t"][:],c["H_rms"][:]))(h5py.File(p+".h5")["constraints"]) for k,p in S.items()}
def frame(i):
    fig=plt.figure(figsize=(12.8,8),dpi=100,facecolor="white")
    for j,(k,name) in enumerate((("today","As in release 0.18"),("new","The coarser box takes every point of the finer one"))):
        ax=fig.add_axes([0.05+0.45*j,0.36,0.41,0.55]); h=h5py.File(S[k]+"_fields/%06d.h5"%i)
        for b in sorted(h,key=lambda n:-h[n].attrs["spacing"]):
            o=h[b].attrs["origin_xyz"]; d=h[b].attrs["spacing"]; v=np.abs(h[b]["H"][:].squeeze()).T; n=v.shape[1]
            if v.shape[0]!=n: pass
            x=o[0]+d*np.arange(v.shape[1]); z=o[2]+d*np.arange(v.shape[0])
            im=ax.pcolormesh(x,z,np.log10(v+1e-30),cmap="Blues",vmin=-8,vmax=-3.5,shading="nearest",rasterized=True)
        ax.add_patch(plt.Circle((0,0),.9,color="#111",zorder=5)); ax.set_xlim(-L,L); ax.set_ylim(-L,L); ax.set_aspect("equal"); ax.set_title(name,fontsize=15,color="#222")
        ax.set_xlabel("x / M"); 
        if j==0: ax.set_ylabel("z / M, along the spin")
    c=fig.add_axes([0.925,0.40,0.012,0.47]); fig.colorbar(im,cax=c); c.set_title("log₁₀ |H|",fontsize=11)
    a=fig.add_axes([0.07,0.075,0.85,0.20])
    for k,col,nm in (("today","#d95f02","as in 0.18"),("new","#1f5fa8","with the change")):
        t,q=H[k]; m=t<=T[i]+1e-6; a.plot(t[m],q[m]*1e5,color=col,lw=2); 
        if m.sum(): a.text(t[m][-1]+3,q[m][-1]*1e5,nm,color="#222",fontsize=11,va="center" if k=="new" else "bottom")
    a.set_xlim(0,450); a.set_ylim(0,1.15e5*max(x[1][x[0]>20].max() for x in H.values())); a.set_xlabel("time / M"); a.set_ylabel("violation, 1.5–2.4 M\n(10⁻⁵)"); a.spines[["top","right"]].set_visible(False); a.grid(alpha=.25)
    fig.text(0.5,0.955,"t = %3.0f M"%T[i],ha="center",fontsize=16,color="#222"); fig.savefig(out+"/%04d.png"%i); plt.close(fig)
if __name__=="__main__":
    print(len(T),len(T2),np.abs(T[:len(T2)]-T2[:len(T)]).max()); a=sys.argv[1:]
    fs=[int(x) for x in a] or range(len(T))
    for k in S:
        h=h5py.File(S[k]+"_fields/%06d.h5"%(fs[-1])); print(k,[ (b,[ "%.1f"%q for q in np.log10(np.percentile(np.abs(h[b]["H"][:])+1e-30,(5,50,95)))],h[b]["H"].shape) for b in h])
    with Pool(4) as p: p.map(frame,fs)
