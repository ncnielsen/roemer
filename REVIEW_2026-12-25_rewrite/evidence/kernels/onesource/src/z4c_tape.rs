//! The hand-written `z4c_rhs_point` (gpu/src/z4c.cu) beside the recorded Rust text, for all numbers: every combination of the options,
//! every pattern of the shift's signs, chi above and not above zero.
use super::*;
include!("flags.rs");
const NP: usize = 343;
fn program(text: &str) -> String {
    format!(r#"#include "<SCRATCH>/areas/kernels/tape.h"
#define __device__
#define __forceinline__ inline
#define __constant__ static const
#define sqrt rec_sqrt
#define fabs rec_fabs
#define fmax rec_fmax
#define fmin rec_fmin
#define pow rec_pow
typedef double real_double;
#define double Num
#define MATTER_NF 6
{text}
void matter_stress_energy(const MatterPoint*, Matter*) {{}}
void matter_rhs(const MatterPoint*, const MatterDerivs*, Num*) {{}}
void matter_radiative(int, Num*, Num*) {{}}
int main(int, char** v) {{
    const int N = 22 * 343; static real_double x[N]; static Num u[N], out[NF_MAX]; real_double c[13];
    FILE* file = fopen(v[1], "rb");
    if (fread(x, 8, N, file) != N) return 1;
    for (int q = 0; q < 22; q++) for (int i = 0; i < 343; i++) u[q * 343 + i] = Num::load(q, i / 49 - 3, i / 7 % 7 - 3, i % 7 - 3, x[q * 343 + i]);
    while (fread(c, 8, 13, file) == 13) {{
        for (int i = 0; i < 3; i++) u[(19 + i) * 343 + 171].v = c[9 + i];
        u[171].v = c[12];
        z4c_rhs_point(u, 3, 3, 3, 7, 0, 7, 22, Num::arg("h", c[0]), Num::arg("eps", c[1]), Num::arg("ko_shift", c[2]), Num::arg("kappa1", c[3]), Num::arg("kappa2", c[4]), Num::arg("eta", c[5]), (int)c[6], (int)c[7], (int)c[8], out);
        for (int i = 0; i < 22; i++) printf("%llx %llx\n", (unsigned long long)out[i].a, (unsigned long long)out[i].b);
    }}
}}
"#)
}
pub fn run() {
    let text = std::fs::read_to_string("<REPO>/gpu/src/z4c.cu").unwrap();
    let text = &text[..text.find("#ifndef Z4C_BLOCKS  // kernels of a whole grid").unwrap()];
    let exe = tape::build(&program(text), "tape_z4c");
    // the same kernel with two terms of the dissipation's stencil in the other order (a last bit)
    let (a, b) = ("15.0 * V(1) - 20.0 * V(0) + 15.0 * V(-1)", "20.0 * V(0) + 15.0 * V(1) + 15.0 * V(-1)");
    let wrong = text.replace(&format!("+ {a}"), &format!("- {b}"));
    assert!(wrong != text);
    let exe_wrong = tape::build(&program(&wrong), "tape_z4c_wrong");
    let (h, eps) = (0.5, 0.1);
    let g = state(7, h);
    let us = soa(g.raw());
    let mut options = Vec::new();
    for formulation in FORMULATION { for lapse in LAPSE { for shift in [nr::Shift::Frozen, nr::Shift::Harmonic].into_iter().chain(DRIVERCOEFFICIENT.map(|coefficient| nr::Shift::GammaDriver { eta: 1.5, coefficient })) {
        for divided in [false, true] { for weight in DISSIPATIONWEIGHT { for ko in [0.0, 0.3] { for ricci in RICCIGAMMA {
            let mut p = nr::Z4cParams::default().with_damping(0.02, 0.3).with_formulation(formulation).with_damping_divided_by_lapse(divided);
            p.gauge.lapse = lapse;
            p.gauge.shift = shift;
            p.dissipation_weight = weight;
            p.ko_shift_weight = ko;
            p.ricci_gamma = ricci;
            options.push(p);
        } } } }
    } } }
    let mut signs = Vec::new();
    for x in [-0.1, 0.0, 0.1] { for y in [-0.1, 0.0, 0.1] { for z in [-0.1, 0.0, 0.1] { for chi in [0.5, -0.01] { signs.push([x, y, z, chi]); } } } }
    let case = |p: &nr::Z4cParams, s: [f64; 4]| {
        let f = gauge_flags(p);
        let eta = if let nr::Shift::GammaDriver { eta, .. } = p.gauge.shift { eta } else { 0.0 };
        [h, eps, p.ko_shift_weight, p.damping.kappa1, p.damping.kappa2, eta, f[0] as f64, f[1] as f64, f[2] as f64, s[0], s[1], s[2], s[3]]
    };
    let mut input = us.clone();
    for p in &options { for &s in &signs { input.extend(case(p, s)); } }
    let t = Instant::now();
    let card = tape::of_kernel(&exe, &input);
    let bad_card = tape::of_kernel(&exe_wrong, &input[..us.len() + 13 * signs.len()]);
    assert_eq!(card.len(), options.len() * signs.len() * F);
    let (mut same, mut all, mut noticed, mut shown, mut tapes) = (0usize, 0usize, 0usize, 0, 0usize);
    let mut by_field = [0usize; F];
    for (i, p) in options.iter().enumerate() {
        let r = trace(true, || {
            let q = params::<Rec>(p, |s, _| push(Node::Arg(s)));
            rhs_point(Taped, push(Node::Arg("h")), push(Node::Arg("eps")), &q, Rec::c(nr::CHI_FLOOR)).to_vec()
        });
        tapes += r.nodes.len();
        for (j, &s) in signs.iter().enumerate() {
            let c = case(p, s);
            let arg = |n: &str| c[["h", "eps", "ko_shift", "kappa1", "kappa2", "eta"].iter().position(|x| *x == n).unwrap()];
            let load = |f: u32, o: [i8; 3]| if o == [0; 3] && f >= 19 { s[f as usize - 19] } else if o == [0; 3] && f == 0 { s[3] } else { us[f as usize * NP + ((o[0] as i32 + 3) * 49 + (o[1] as i32 + 3) * 7 + o[2] as i32 + 3) as usize] };
            let rust = tape::hashes(&r, load, arg);
            let k = &card[(i * signs.len() + j) * F..][..F];
            for f in 0..F { all += 1; if rust[f] == k[f] { same += 1 } else { by_field[f] += 1 } }
            if rust != k && shown < 4 { shown += 1; println!("  not the same operations: {p:?}, shift and chi {s:?}, fields {:?}", (0..F).filter(|&f| rust[f] != k[f]).collect::<Vec<_>>()); }
            if i == 0 { noticed += (0..F).filter(|&f| rust[f] != bad_card[j * F + f]).count(); }
        }
    }
    println!("Z4c kernel, all numbers: {} combinations of the options x {} patterns of signs: {same} of {all} results come from the same operations as in the Rust text; by field {by_field:?}; {:.0} s, {} million operations compared", options.len(), signs.len(), t.elapsed().as_secs_f64(), tapes * signs.len() / 1_000_000);
    println!("the kernel with two terms of the dissipation exchanged: {noticed} of {} results are noticed", signs.len() * F);
}
