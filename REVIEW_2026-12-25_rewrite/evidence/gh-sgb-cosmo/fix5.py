p='<SCRATCH>/reviews/gh-sgb-cosmo.md'
s=open(p).read()
def r(a,b,n=1):
    global s
    assert s.count(a)==n,(s.count(a),a[:90])
    s=s.replace(a,b)
r("The face values were corrected afterwards (`midpoint4`, `W/cosmology/fluid.rs:153`, commit 7a261c0b, 20 Dec).","The numbers were written on 16 and 17 December (commits 801fe017, 9b22b505); the face values were corrected on the 20th\n  (`midpoint4`, `W/cosmology/fluid.rs:153`, commit 7a261c0b).")
r("What is truly its own (random field, long-wavelength data, second-order reference, Ω_GW, background check; about 1,500 lines) is initial data and measurements.","What is truly its own is initial data and measurements (random field, long-wavelength data, second-order reference, Ω_GW, background check: 831 lines today), and the fluid as a matter model (369).")
r("cosmology about 3,470. My estimate for the shape above: GH and sGB together about 3,500, cosmology about 2,200.","cosmology 3,471. My estimate for the shape above, tests included: GH and sGB together about 3,500, cosmology about 2,200.")
open(p,'w').write(s)
import re
print([l for l in s.split('\n') if l.startswith('## ')]); print(len(re.findall(r'^### GSC-\d+\.',s,re.M)),'findings'); print([m for m in re.findall(r'^### (GSC-\d+)\.',s,re.M)])
print('table columns:', {l.count('|') for l in s.split('\n') if l.startswith('| a = ') or l.startswith('| same') or l.startswith('| sGB (')})
