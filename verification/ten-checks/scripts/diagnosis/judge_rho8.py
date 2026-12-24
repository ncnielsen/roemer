"""The wave at A = 0.02 with rho = 8 (plan_repairs.md, "After the first verdicts of part 2"). usage: judge_rho8.py OUT_DIR REF_DIR [shifted]
With "shifted" the marks 4a and 4b of the new check.
The program's smallest and largest lapse at rho = 8 are over 400 points, the reference's over 200: a difference of about 1e-6 at a smooth extremum."""
import sys,os,math
out,ref=sys.argv[1:3]; w=.01; kind='shifted' if sys.argv[3:]==['shifted'] else 'plain'
b={}
for l in open(f'{ref}/ref_0.02_{kind}_400.txt'):
    if l[0]!='#': q=[float(v) for v in l.split()]; b[round(q[0])]=q
D={}
for r,k in((1,0),(2,1),(4,2),(8,2)):
    f=f'{out}/{"shifted-" if kind=="shifted" else ""}gauge-wave-0.02_{r}_z4c_0.02_0_0.25_1000_puncture-ch_every=10.csv'
    if not os.path.exists(f): f+='.part'
    D[r]={}
    for l in open(f):
        q=l.split(',')
        if l[0].isdigit() and len(q)>5: T=round(float(q[0])); D[r][T]=max(abs(float(q[3])-b[T][1+2*k]),abs(float(q[4])-b[T][2+2*k]))/w
print('largest difference of the lapse up to T, % of the wave, rho = 1, 2, 4, 8; ratio 2:4, 4:8; order 4:8')
for T in range(100,max(D[8])+1,100):
    m={r:100*max(v for t,v in D[r].items() if t<=T) for r in D}
    print(T,*(f'{m[r]:.3f}' for r in D),f'{m[2]/m[4]:.1f} {m[4]/m[8]:.1f}',f'{math.log2(m[4]/m[8]):.2f}')
if max(D[8])==1000:
    x=max(D[8].values()); y=max(D[4].values())
    if kind=='shifted':
        o=math.log2(y/x); print(f'4a to T=1000: {100*x:.2f} % (mark 5 %) ->','PASS' if x<=.05 else 'FAIL',f'| 4b order {o:.2f} (mark 3.5 to 4.5) ->','PASS' if 3.5<=o<=4.5 else 'FAIL')
    else:
        print(f'to T=1000: {100*x:.2f} %, 1/{y/x:.1f} of rho=4 ->','as predicted for truncation error (at most 1/8)' if x<=y/8 else 'REFUTED: more than half' if x>y/2 else 'between: not decided')
