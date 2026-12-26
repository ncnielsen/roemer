#!/usr/bin/env python3
"""Plants many switchable faults ("mutants") in one copy of the core crate.
   gen.py          : choose sites at random per area, write them into ws/solver, let `cargo check` reject the ones that do not
                     compile, replace those, until the copy compiles. Result: mutants.json
Each fault is a guard `crate::mutant::x(ID, ...)`; MUTANT=<id> in the environment switches one on. With no fault on, every
expression keeps its value bit for bit (x*1.0, x + 0, cond ^ false)."""
import re,os,random,json,subprocess,shutil,sys
S='<SCRATCH>'; W=S+'/work/roemer/solver/src'; Q=S+'/areas/test-quality'; D=Q+'/ws/solver/src'
random.seed(20261225)
SKIP=re.compile(r'test|every_key|emag_diagnosis|magnetised_star|cosmology/convergence|identity_v1|legacy|upgrade|prelude')
AREAS=[('spacetime',r'^spacetime/(?!gh|sgb|cosmology)'),('gh-sgb-cosmology',r'^spacetime/(gh|sgb|cosmology)'),
 ('eos-mhd',r'^hydro/(eos|mhd)'),('neutrinos-tracers',r'^hydro/(m1|neutrinos|tracers|fluid_tree/transport)'),('hydro',r'^hydro/'),
 ('mesh',r'^mesh/'),('initial-data',r'^initial_data/'),('fields',r'^fields/'),('analysis',r'^analysis/'),('cce',r'^cce/'),('run',r'^run/')]
PER={'spacetime':50,'gh-sgb-cosmology':40,'eos-mhd':45,'neutrinos-tracers':40,'hydro':55,'mesh':45,'initial-data':45,'fields':35,'analysis':45,'cce':35,'run':50}
def area(rel):
    for n,r in AREAS:
        if re.search(r,rel): return n
    return None
def nontest(s):
    m=re.search(r'\n[ \t]*#\[cfg\((?:all\()?test[^\]]*\]\s*\n(?:[ \t]*#\[[^\]]*\]\s*\n)*[ \t]*(?:pub(?:\([a-z]+\))? )?mod \w+ \{',s)
    return s[:m.start()] if m else s
FL=re.compile(r'(?<![\w.\]])(\d+\.\d*(?:e[+-]?\d+)?|\d+e[+-]?\d+)(?![\w.(])')
def balanced(t):
    d=0
    for c in t:
        if c in '([{': d+=1
        elif c in ')]}':
            d-=1
            if d<0: return False
    return d==0
def candidates(rel):
    s=nontest(open(os.path.join(W,rel)).read()); out=[]; depth=0; infn=[]; pend=False
    skipconst=False
    for ln,l in enumerate(s.split('\n')):
        raw=l; t=l.strip()
        code=re.sub(r'//.*$','',l)
        nostr=re.sub(r'"(?:\\.|[^"\\])*"',lambda m:'"'+'_'*(len(m.group(0))-2)+'"',code)
        nostr=re.sub(r"'(?:\\.|[^'\\])'","'_'",nostr)
        isfn=re.search(r'\bfn \w+',nostr) is not None
        inside=len(infn)>0
        if isfn: pend=True
        opened=nostr.count('{'); closed=nostr.count('}')
        ok=inside and not isfn and not t.startswith(('//','#','*','const ','pub const','static ','use ','fn ','assert','debug_assert','panic','unreachable','return Err','Err(','Some(','None')) \
           and 'format!' not in nostr and 'println' not in nostr and 'vec![' not in nostr and '=>' not in nostr and len(code.rstrip())==len(l.rstrip())
        if ok and '"' not in nostr:
            for m in FL.finditer(nostr):
                if m.group(1) in ('0.0','0.','1e-12','1e-9','1e-300','1e300') : continue
                a,b=m.span(1)
                out.append((ln,'FLOAT',l[:a]+'crate::mutant::f(@, '+m.group(1)+')'+l[b:],f'{m.group(1)} -> {m.group(1)} * 1.1'))
            m=re.match(r'^(\s*[A-Za-z_][\w.\[\]\*\(\)\s+:,]*?) (\+=|-=) (.+);\s*$',nostr)
            if m and balanced(m.group(3)) and balanced(m.group(1)):
                a=m.start(3); rhs=l[m.start(3):m.end(3)]
                out.append((ln,'SIGN',l[:a]+'crate::mutant::s(@) * ('+rhs+');','sign of the added term'))
            for m in re.finditer(r'(?<=[\w)\]]) ([+-]) (?=[\w(])',nostr):
                a=m.end()
                out.append((ln,'SIGN',l[:a]+'crate::mutant::s(@) * '+l[a:],f'sign after "{l[max(0,m.start()-14):m.end()].strip()}"'))
            m=re.match(r'^(\s*(?:\} else )?if )(.+)( \{\s*)$',nostr)
            if m and 'let ' not in m.group(2) and balanced(m.group(2)):
                out.append((ln,'COND',l[:m.end(1)]+'crate::mutant::b(@, '+l[m.end(1):m.end(2)]+')'+l[m.end(2):],'condition negated'))
            for m in re.finditer(r'(?<=[\w)\]] )([+-]) (\d+)(?![\w.])',nostr):
                a,b=m.span(2)
                out.append((ln,'INT',l[:a]+'crate::mutant::i(@, '+m.group(2)+')'+l[b:],f'{m.group(0)} -> {m.group(1)} {int(m.group(2))+1}'))
            m=re.match(r'^(\s*)((?:self\.|[a-z_]\w*(?:\.|::))[\w.:]+\(.*\)\??;)\s*$',nostr)
            if m and balanced(m.group(2)) and not re.match(r'^\s*(let|return|break)',nostr):
                out.append((ln,'DELETE',m.group(1)+'if !crate::mutant::on(@) { '+l[m.start(2):m.end(2)]+' }','statement removed'))
            m=re.match(r'^(\s*)([a-z_][\w.\[\]\s+*]*\.[\w.\[\]\s+*]* = .+;)\s*$',nostr)
            if m and balanced(m.group(2)) and not re.match(r'^\s*(let|return|break)',nostr):
                out.append((ln,'DELETE',m.group(1)+'if !crate::mutant::on(@) { '+l[m.start(2):m.end(2)]+' }','assignment removed'))
        if pend and opened:
            infn.append(depth); pend=False
        if pend and nostr.rstrip().endswith(';'): pend=False
        depth+=opened-closed
        while infn and depth<=infn[-1]: infn.pop()
    return [(rel,)+c+(s.split('\n')[c[0]],) for c in out]
def load():
    pool={a:[] for a in PER}
    for d,_,fs in os.walk(W):
        for f in fs:
            rel=os.path.relpath(os.path.join(d,f),W)
            if not f.endswith('.rs') or SKIP.search(rel): continue
            a=area(rel)
            if a: pool[a]+=candidates(rel)
    return pool
KW={'FLOAT':1.0,'SIGN':1.4,'COND':1.2,'INT':0.7,'DELETE':1.0}
def main():
    pool=load()
    print('candidate sites per area:',{a:len(v) for a,v in pool.items()})
    chosen={}; used=set(); bad=set(); nid=0
    def pick(a):
        nonlocal nid
        # an operator by weight, then a line at random among its sites: unbiased within (area, operator)
        for _ in range(1000):
            ops=[o for o in KW if any(c[2]==o for c in pool[a])]
            o=random.choices(ops,[KW[x] for x in ops])[0]
            c=random.choice([c for c in pool[a] if c[2]==o])
            key=(c[0],c[1])
            if key in used or (c[0],c[1],c[3]) in bad: continue
            used.add(key); nid+=1
            chosen[nid]=dict(id=nid,area=a,file=c[0],line=c[1]+1,op=c[2],new=c[3],what=c[4],old=c[5]); return
    for a,n in PER.items():
        for _ in range(n): pick(a)
    lib=open(W+'/lib.rs').read()
    for it in range(30):
        # write
        by={}
        for m in chosen.values(): by.setdefault(m['file'],[]).append(m)
        for d,_,fs in os.walk(W):
            for f in fs:
                p=os.path.join(d,f); rel=os.path.relpath(p,W)
                if rel=='lib.rs' or not f.endswith('.rs'): continue
                t=open(p).read()
                if rel in by:
                    ls=t.split('\n')
                    for m in by[rel]:
                        assert ls[m['line']-1]==m['old'],(rel,m)
                        ls[m['line']-1]=m['new'].replace('@',str(m['id']))
                    t='\n'.join(ls)
                q=os.path.join(D,rel)
                if open(q).read()!=t: open(q,'w').write(t)
        l2=lib.replace('\npub mod ','\n#[doc(hidden)]\npub mod mutant;\npub mod ',1)
        assert 'pub mod mutant' in l2
        if open(D+'/lib.rs').read()!=l2: open(D+'/lib.rs','w').write(l2)
        shutil.copy(Q+'/mutant.rs',D+'/mutant.rs')
        env=dict(os.environ,CARGO_TARGET_DIR=S+'/target_mut',CARGO_BUILD_JOBS='2')
        r=subprocess.run(['nice','-n','15','cargo','check','--offline','--release','-p','numerical-relativity','--lib','--message-format=json'],cwd=Q+'/ws',env=env,capture_output=True,text=True)
        errs=set(); other=[]
        for line in r.stdout.split('\n'):
            if not line.startswith('{'): continue
            j=json.loads(line)
            if j.get('reason')!='compiler-message': continue
            m=j['message']
            if m['level']!='error': continue
            hit=False
            for sp in m.get('spans',[]):
                rel=os.path.relpath(os.path.join(Q,'ws',sp['file_name']),D)
                for c in list(chosen.values()):
                    if c['file']==rel and sp['line_start']<=c['line']<=sp['line_end']: errs.add(c['id']); hit=True
            if not hit and m.get('spans'): other.append(m['rendered'][:600])
        print(f'round {it}: exit {r.returncode}, {len(chosen)} planted, {len(errs)} do not compile, {len(other)} errors elsewhere',flush=True)
        if r.returncode==0: break
        if not errs:
            print('\n'.join(other[:4])); print(r.stderr[-2000:]); sys.exit(1)
        for i in errs:
            c=chosen.pop(i); bad.add((c['file'],c['line']-1,c['new'])); pick(c['area'])
    json.dump(dict(mutants=sorted(chosen.values(),key=lambda m:m['id']),candidates={a:len(v) for a,v in pool.items()}),open(Q+'/mutants.json','w'),indent=1)
    import collections
    print(collections.Counter((m['area']) for m in chosen.values())); print(collections.Counter((m['op']) for m in chosen.values()))
main()
