"""One field f near the outer edge, spherical, speed v.  Rule with the interior's rate: f_t = -v (f - f0)/r - v f_r + [f_t + v (f - f0)/r + v f_r](inside) (r_in/r)^p.
What does it do to a field that has settled to something that is not f0?  In: r_in = one spacing further in."""
import sympy as sp
r,h,p,v,d,q=sp.symbols('r h p v delta q',positive=True)
for name,f in (('a constant offset delta',d),('a tail q/r (the rule was made for it)',q/r),('a tail q/r^2',q/r**2)):
    S=lambda x: v*f.subs(r,x)/x+v*sp.diff(f,r).subs(r,x) if f.has(r) else v*f/x
    rate=sp.simplify(-S(r)+S(r-h)*((r-h)/r)**p)
    print(name,':',[ (P, sp.factor(sp.series(sp.simplify(rate.subs(p,P)),h,0,2).removeO())) for P in (1,2,3)], ' without the interior\'s rate:',sp.simplify(-S(r)))
