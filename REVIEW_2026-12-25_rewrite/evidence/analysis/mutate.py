# wrong versions of the analysis code, chosen at run time by ANA_MUT=<number> (0: the original)
import re
R="<SCRATCH>/areas/analysis/mut/solver/src/"
def sub(path, pairs, tail=None, before=None):
    t=open(R+path).read()
    for a,b in pairs:
        assert t.count(a)==1, (path,a,t.count(a)); t=t.replace(a,b)
    if tail:
        assert t.count(before)>=1,(path,before); i=t.index(before); t=t[:i]+tail+t[i:]
    open(R+path,"w").write(t)
M="crate::analysis::mutant"
t=open(R+"analysis/mod.rs").read()
open(R+"analysis/mod.rs","w").write(t+"\n/// (review only) which wrong version runs\npub fn mutant(k: u32) -> bool { static M: std::sync::OnceLock<u32> = std::sync::OnceLock::new(); *M.get_or_init(|| std::env::var(\"ANA_MUT\").ok().and_then(|v| v.parse().ok()).unwrap_or(0)) == k }\n")
sub("analysis/psi4.rs",[
 ("[a * (m as f64 * phi).cos(), a * (m as f64 * phi).sin()]", f"let a = if {M}(3) && l % 2 == 1 {{ -a }} else {{ a }}; let m = if {M}(1) {{ -m }} else {{ m }};\n    [a * (m as f64 * phi).cos(), a * (m as f64 * phi).sin()]"),
 ("let sgn_m = if m.rem_euclid(2) == 0 { 1.0 }", f"let sgn_m = if m.rem_euclid(2) == 0 || {M}(2) {{ 1.0 }}"),
 ("let power = r2 / (16.0 * std::f64::consts::PI) * p;", f"let power = r2 / (16.0 * std::f64::consts::PI) * p * if {M}(4) {{ 2.0 }} else {{ 1.0 }};"),
 ("pub fn psi4_from_eb(e: &[f64; 6], b: &[f64; 6], g: &[f64; 6], x: [f64; 3]) -> [f64; 2] {", f"pub fn psi4_from_eb(e: &[f64; 6], b: &[f64; 6], g: &[f64; 6], x: [f64; 3]) -> [f64; 2] {{\n    let nb = b.map(|v| -v); let b = if {M}(10) {{ &nb }} else {{ b }};"),
])
sub("analysis/waveforms.rs",[
 ("    (c * e, c * j)\n", f"    (c * e * if {M}(5) {{ 2.0 }} else {{ 1.0 }}, c * j * if {M}(6) {{ -1.0 }} else {{ 1.0 }})\n"),
 ("    ffi_integrals(psi4, dt, omega0).1\n", f"    let mut v = ffi_integrals(psi4, dt, omega0).1;\n    if {M}(7) {{ for c in v.iter_mut() {{ *c = [-c[0], -c[1]]; }} }}\n    v\n"),
 ("    let lam = (l - 1.0) * (l + 2.0);\n", f"    let l = if {M}(8) {{ 2.0 }} else {{ l }};\n    let lam = (l - 1.0) * (l + 2.0);\n"),
 ("pub fn areal_radius(r: f64, m: f64) -> f64 {", f"pub fn areal_radius(r: f64, m: f64) -> f64 {{\n    if {M}(16) {{ return r; }}"),
 ("pub fn tortoise(areal: f64, m: f64) -> f64 {", f"pub fn tortoise(areal: f64, m: f64) -> f64 {{\n    if {M}(15) {{ return areal; }}"),
])
sub("analysis/sphere.rs",[("                    weight: w[k] * dphi,", f"                    weight: w[k] * dphi * if {M}(9) && (k == 0 || k + 1 == n_theta) {{ 0.5 }} else {{ 1.0 }},")])
sub("analysis/horizon.rs",[
 ("pub fn horizon_spin(g: &Z4cGrid","fn horizon_spin_inner(g: &Z4cGrid"),
 ("pub fn horizon_akv(g: &Z4cGrid","fn horizon_akv_inner(g: &Z4cGrid"),
 ("        Some((gm, km, dgm))\n", f"        if {M}(19) {{ km = km.map(|v| -v); }}\n        Some((gm, km, dgm))\n"),
],tail=f"""/// (review only)
pub fn horizon_spin(g: &Z4cGrid, h: &Horizon, n_theta: usize) -> Option<HorizonSpin> {{
    let mut s = horizon_spin_inner(g, h, n_theta)?;
    if {M}(11) {{ s.angular_momentum.swap(0, 1); }}
    if {M}(12) {{ let mi = h.irreducible_mass; s.mass = (mi * mi + 2.0 * (s.mass * s.mass - mi * mi)).sqrt(); }}
    if {M}(17) {{ s.angular_momentum = s.angular_momentum.map(|v| -v); }}
    Some(s)
}}
/// (review only)
pub fn horizon_akv(g: &Z4cGrid, h: &Horizon, n_theta: usize, l_akv: usize, n_max: usize) -> Option<HorizonAkv> {{
    let mut a = horizon_akv_inner(g, h, n_theta, l_akv, n_max)?;
    if {M}(13) {{ a.angular_momentum = -a.angular_momentum; }}
    if {M}(18) && n_max >= 2 {{ a.mass_multipoles[2] *= -1.0; }}
    if {M}(21) {{ a.axis.swap(0, 1); }}
    Some(a)
}}

""",before="/// The projections of Θ on the real harmonics up to l_max")
sub("analysis/fields_output.rs",[("b[5], b[4], b[3]);", f"if {M}(20) {{ b[3] }} else {{ b[5] }}, b[4], if {M}(20) {{ b[5] }} else {{ b[3] }});")])
sub("spacetime/z4c_grid.rs",[("    pub fn adm_angular_momentum_z(&self, radius: f64, n_theta: usize) -> f64 {", f"    pub fn adm_angular_momentum_z(&self, radius: f64, n_theta: usize) -> f64 {{\n        let v = self.adm_angular_momentum_z_inner(radius, n_theta);\n        if {M}(14) {{ -v }} else {{ v }}\n    }}\n    fn adm_angular_momentum_z_inner(&self, radius: f64, n_theta: usize) -> f64 {{")])
print("patched")
