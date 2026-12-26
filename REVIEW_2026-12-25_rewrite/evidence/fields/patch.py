import re,sys
root,body=sys.argv[1],open(sys.argv[2]).read()
def rd(p): return open(root+'/'+p).read()
def wr(p,t): open(root+'/'+p,'w').write(t)
t=rd('Cargo.toml')
t=re.sub(r'members = \[.*?\]','members = ["solver"]',t,count=1,flags=re.S)
t=re.sub(r'default-members = \[.*?\]','default-members = ["solver"]',t,count=1,flags=re.S)
t=t.replace('[profile.release]\nlto = "fat"','[profile.release]\nlto = false\ncodegen-units = 16\nopt-level = 3\ndebug = 1')
wr('Cargo.toml',t)
def end(s,k):
    n=0
    for m in range(k,len(s)):
        n+=(s[m]=='{')-(s[m]=='}')
        if n==0: return m+1
RHS='fn rhs(&self, p: &MatterPoint, d: &MatterDerivs, out: &mut [f64]) {'
MAT='fn stress_energy(&self, p: &MatterPoint) -> StressEnergy {'
def wrap(s,ty,sig,new,w):
    at=re.search(r'impl (\S*::)?Matter for '+ty+r'\b',s).start(); i=s.index(sig,at); e=end(s,i+len(sig)-1); fn=s[i:e]
    s=s[:i]+w+s[e:]
    return s+'\nimpl %s {\n    %s\n}\n'%(ty,fn.replace(sig,new,1))
RT=RHS.replace('fn rhs','fn true_rhs'); MT=MAT.replace('fn stress_energy','fn true_matter')
def both(p,ty,r,m,prer='',prem=''):
    s=rd(p)
    s=wrap(s,ty,RHS,RT,RHS+'\n        self.true_rhs(p, d, out);\n        '+prer+'crate::fields::mutate::'+r+';\n    }')
    s=wrap(s,ty,MAT,MT,MAT+'\n        let mut t = self.true_matter(p);\n        '+prem+'crate::fields::mutate::'+m+';\n        t\n    }')
    wr(p,s)
both('solver/src/fields/proca.rs','ProcaField','proca_rhs(self.kappa, p, d, out)','proca_matter(self.mu, p, &mut t)')
v='let (_v, _vp) = self.potential.eval(p.fields[0] * p.fields[0] + p.fields[1] * p.fields[1]);\n        '
both('solver/src/fields/complex_scalar.rs','ComplexScalarField','complex_rhs(_vp, p, d, out)','complex_matter(_v, p, &mut t)',v,v)
both('solver/src/spacetime/matter.rs','ScalarField','real_rhs(p, d, out)','real_matter(p, &mut t)')
s=rd('solver/src/fields/maxwell.rs')
for f in ('maxwell_rhs','em_matter','cleaning_terms'):
    assert s.count('pub fn %s('%f)==1; s=s.replace('pub fn %s('%f,'pub fn %s_true('%f)
s+='''
type V3 = [f64; 3];
#[allow(clippy::too_many_arguments, missing_docs)]
pub fn maxwell_rhs(e: &V3, b: &V3, gamma: &[f64; 6], ktr: f64, alpha: f64, beta: &V3, current: &V3, d: &MaxwellDerivs) -> (V3, V3) {
    let (mut ed, mut bd) = maxwell_rhs_true(e, b, gamma, ktr, alpha, beta, current, d);
    match crate::fields::mutate::which() {
        41 => for i in 0..3 { ed[i] -= 2.0 * alpha * ktr * e[i]; },
        42 => for i in 0..3 { for j in 0..3 { ed[i] += e[j] * d.dbeta[j][i]; } },
        47 => for i in 0..3 { bd[i] -= 2.0 * alpha * ktr * b[i]; },
        48 => { let bl = lower(gamma, b); let s = 1.0 / det6(gamma).sqrt(); for i in 0..3 { let (j, k) = ((i + 1) % 3, (i + 2) % 3); ed[i] -= s * (d.dalpha[j] * bl[k] - d.dalpha[k] * bl[j]); } }
        _ => {}
    }
    (ed, bd)
}
#[allow(missing_docs)]
pub fn em_matter(e: &V3, b: &V3, gamma: &[f64; 6]) -> (f64, V3, [f64; 6], f64) {
    let (mut r, mut si, mut sij, mut s) = em_matter_true(e, b, gamma);
    match crate::fields::mutate::which() {
        43 => si = si.map(|v| -v),
        44 => { r *= 2.0; s *= 2.0; si = si.map(|v| 2.0 * v); sij = sij.map(|v| 2.0 * v); }
        45 => sij = sij.map(|v| 2.0 * v),
        _ => {}
    }
    (r, si, sij, s)
}
#[allow(clippy::too_many_arguments, missing_docs)]
pub fn cleaning_terms(e: &V3, b: &V3, psi: f64, phi: f64, gamma: &[f64; 6], alpha: f64, beta: &V3, kappa: f64, d: &MaxwellDerivs, dpsi: &V3, dphi: &V3) -> (V3, V3, f64, f64) {
    let (ge, gb, mut pd, fd) = cleaning_terms_true(e, b, psi, phi, gamma, alpha, beta, kappa, d, dpsi, dphi);
    if crate::fields::mutate::which() == 46 {
        let gi = inverse(gamma);
        for i in 0..3 { for j in 0..3 { for k in 0..3 { pd += alpha * 0.5 * gi[sym6(j, k)] * d.dgamma[i][sym6(j, k)] * e[i]; } } }
    }
    (ge, gb, pd, fd)
}
'''
wr('solver/src/fields/maxwell.rs',s)
wr('solver/src/fields/mutate.rs','//! Review only.\n#![allow(missing_docs, clippy::all, dead_code)]\nuse crate::spacetime::matter::{MatterDerivs, MatterPoint, StressEnergy};\n'+body)
m=rd('solver/src/fields/mod.rs'); wr('solver/src/fields/mod.rs',m+'\n#[allow(missing_docs)]\npub mod mutate;\n')
