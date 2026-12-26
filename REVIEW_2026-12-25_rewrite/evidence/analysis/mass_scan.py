import sys; A="<SCRATCH>/areas/analysis/"; sys.path[:0]=[A+"pypkg",A+"py"]
import numerical_relativity as nr
E=43.37142632
for m in (0.0,0.05,0.1,0.2,0.5,1.0):
    w=nr.waves(A+"pipe/wave.h5",mass=m,order=2); w1=nr.waves(A+"pipe/wave.h5",mass=m,order=1)
    print(f"mass given {m} (the wave's is 0): E extrapolated / E: order 2 {w.e_rad_inf/E:.3f}, order 1 {w1.e_rad_inf/E:.3f}; from single spheres {[round(float(v/E),3) for v in w.e_rad]}, formula {[round(float(v/E),3) for v in w.e_rad_formula]}; notes {w.notes}")
