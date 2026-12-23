"""Growth rate times h on one flat face for C3 (Z along the face's normal, narrow second derivatives); the other fields leave along `tilt`.
Columns: k_y h = 0, 0.1, 0.3, 0.6, 1, 1.5, 2, 2.5."""
import itertools, face
for fam,tt,tilt in itertools.product(("sbp","biased"),("somm","psi0"),((1.,0.),(.9,.4359),(.8,.6),(.6,.8))):
    g=[face.growth(16,k,"C",family=fam,narrow=True,znormal=True,tt=tt,tilt=tilt) for k in (0,.1,.3,.6,1.,1.5,2.,2.5)]
    print(fam,tt,tilt,' '.join('%7.4f'%a for a in g),flush=True)
