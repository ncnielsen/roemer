import h5py,sys,numpy as np
for r in sys.argv[1:]:
    f=h5py.File(f'/home/ncn/runs/runaway/out/{r}/{r}.h5')
    for k in f:
        if k.startswith('hor'):
            g=f[k]; print(r,'t M_irr r_mean residual J M_H chi')
            for i in range(len(g['t'])): J=np.sqrt(sum(g['J_'+q][i]**2 for q in 'xyz')); print('%5.1f'%g['t'][i],*['%.4f'%v for v in (g['M_irr'][i],g['mean_radius'][i],g['residual'][i],J,g['M_H'][i],g['chi'][i])])
