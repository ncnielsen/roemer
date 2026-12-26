"""Plants faults in a copy of the outputs and asks judge.py to notice each.  python3 test_judge.py FOLDER_OF_OUTPUTS"""
import sys,os,shutil,subprocess,tempfile
here=os.path.dirname(os.path.abspath(__file__)); D=sys.argv[1]
def judge(folder):
    p=subprocess.run([sys.executable,'-B',os.path.join(here,'judge.py'),folder],capture_output=True,text=True)
    w=p.stdout.strip().split('\n')[-1].replace(',','').split(); assert w[0]=='marks:',p.stdout[-300:]+p.stderr
    return int(w[1]),int(w[3]),int(w[5]),p.returncode
def change(name,column,test,value):
    """in the named files, puts value (a function of the old one) into one column of the rows that pass the test"""
    def f(d):
        n=0
        for x in os.listdir(d):
            if not x.startswith(name) or not x.endswith('.csv'): continue
            out=[]
            for l in open(os.path.join(d,x)):
                w=l.rstrip('\n').split(',')
                if l[0].isdigit() and test(float(w[0])):
                    n+=1
                    if value is None: continue
                    w[column]=repr(value(float(w[column])))
                out.append(','.join(w)+'\n')
            open(os.path.join(d,x),'w').writelines(out)
        assert n,name
    return f
nan=float('nan')
def empty(d):
    for x in os.listdir(d): os.remove(os.path.join(d,x))
def no_ccz4(d):
    for x in os.listdir(d):
        if '_ccz4_' in x: os.remove(os.path.join(d,x))
FAULTS={'an empty folder':empty,'no run of CCZ4':no_ccz4,
 'row 4b cut at T = 101':change('gauge-wave-0.1_2_z4c_1_1',0,lambda T:T>101,None),
 'row 7 cut at t = 10':change('gowdy-expanding_4_z4c_0.05_1_0.25_45',0,lambda T:T>9,None),
 'an output left out':change('gowdy-collapsing_4_ccz4',0,lambda T:T==500,None),
 'row 4a, an error of a million':change('gauge-wave-0.1_4_ccz4',4,lambda T:T>=400,lambda v:1e6),
 'row 5a, an error of a million':change('shifted-gauge-wave-0.01_4_ccz4',4,lambda T:T>=950,lambda v:1e6),
 'row 6a, an error of a million':change('shifted-gauge-wave-0.1_4_ccz4',4,lambda T:T>=950,lambda v:1e6),
 'row 2a, a wave that runs ahead':change('linear-wave_1_ccz4_0.8_1_0.25_1000_specified_full',1,lambda T:True,lambda v:-v),
 'row 8b, not finite':change('gowdy-collapsing_4_ccz4',4,lambda T:950<=T<=960,lambda v:nan),
 'row 3d, not finite':change('gauge-wave-0.01_2_z4c_0.02',7,lambda T:T>=500,lambda v:nan),
 'row 6a, not finite':change('shifted-gauge-wave-0.1_2_ccz4',1,lambda T:T>900,lambda v:nan)}
good=judge(D); print('as stored: %d pass, %d fail, %d missing'%good[:3]); assert good[2]==0 and sum(good[:3])==162
missed=[]
for what,fault in FAULTS.items():
    with tempfile.TemporaryDirectory() as t:
        d=os.path.join(t,'out'); shutil.copytree(D,d); fault(d); r=judge(d)
    ok=r[0]<good[0] and sum(r[:3])==162 and r[3]!=0
    print('%-34s %d pass, %d fail, %d missing: %s'%((what,)+r[:3]+('noticed' if ok else 'NOT NOTICED',)))
    if not ok: missed.append(what)
sys.exit(1 if missed else 0)
