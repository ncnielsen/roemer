//! The second system: the generalized harmonic right-hand side at a point (`gh/equations.rs`, `rhs_point`).
use super::emit::*;
use super::gh_physics;
use super::real::*;
use super::tape;
use numerical_relativity::spacetime::gh::equations as eq;
pub use eq::{G, H, NF, PAIRS, Q, SYM4};
const WORK: &str = "<REPO>";
const AREA: &str = "<SCRATCH>/areas/kernels";

#[derive(Clone, Copy)]
pub struct GhParams<R> { pub gamma0: R, pub mu_l: R, pub mu_s: R, pub exponent: R, pub velocity: [R; 3], pub with_l: bool, pub with_s: bool }
/// Numbers a point gives: u, dg, ddg, dq, dh.
pub const IN: usize = 24 + 30 + 60 + 30 + 12;
const ARGS: [&str; 7] = ["gamma0", "mu_l", "mu_s", "exponent", "v0", "v1", "v2"];
#[inline(always)]
fn rhs<R: Real>(x: impl Fn(usize) -> R, a: impl Fn(usize) -> R, on: [bool; 2]) -> [R; NF] {
    use std::array::from_fn;
    let u: [R; NF] = from_fn(&x);
    let d = gh_physics::GhDerivs { dg: from_fn(|i| from_fn(|c| x(24 + i * 10 + c))), ddg: from_fn(|i| from_fn(|c| x(54 + i * 10 + c))), dq: from_fn(|i| from_fn(|c| x(114 + i * 10 + c))), dh: from_fn(|i| from_fn(|c| x(144 + i * 4 + c))) };
    gh_physics::rhs_point(&u, &d, &GhParams { gamma0: a(0), mu_l: a(1), mu_s: a(2), exponent: a(3), velocity: [a(4), a(5), a(6)], with_l: on[0], with_s: on[1] })
}
type Rows = unsafe extern "C" fn(*const f64, *mut f64, i64, *const f64);
unsafe extern "C" { fn dlopen(p: *const i8, f: i32) -> *mut std::ffi::c_void; fn dlsym(h: *mut std::ffi::c_void, s: *const i8) -> *mut std::ffi::c_void; }
fn compile(text: &str, name: &str, flags: &[&str]) -> Rows {
    let base = format!("{}/{name}", std::env::var("TMPDIR").unwrap());
    std::fs::write(format!("{base}.cpp"), text).unwrap();
    let o = std::process::Command::new("g++").args(["-O2", "-w", "-ffp-contract=off", "-shared", "-fPIC", "-o", &format!("{base}.so"), &format!("{base}.cpp")]).args(flags).output().unwrap();
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr).lines().take(12).collect::<Vec<_>>().join("\n"));
    let (p, s) = (std::ffi::CString::new(format!("{base}.so")).unwrap(), c"rows");
    unsafe { let h = dlopen(p.as_ptr(), 2); assert!(!h.is_null()); let f = dlsym(h, s.as_ptr()); assert!(!f.is_null()); std::mem::transmute(f) }
}
pub fn run() {
    let kernel = std::fs::read_to_string(format!("{WORK}/gpu/src/gh.cu")).unwrap();
    let kernel = &kernel[..kernel.find("// GhGrid::set_shift_term at one point").unwrap()];
    let ln = &kernel[kernel.find("__device__ double gh_ln(").unwrap()..kernel.find("// equations::rhs_point.").unwrap()];
    let cuda = "#include <cmath>\n#include <cstring>\n#define __device__ static\n#define __forceinline__ inline\n#define __constant__ static const\nstatic inline long long __double_as_longlong(double x) { long long i; std::memcpy(&i, &x, 8); return i; }\nstatic inline double __longlong_as_double(long long i) { double x; std::memcpy(&x, &i, 8); return x; }\n";
    let np = 520;
    let mut seed = 88172645463325252u64;
    let mut rnd = || { seed ^= seed << 13; seed ^= seed >> 7; seed ^= seed << 17; (seed >> 11) as f64 / (1u64 << 52) as f64 - 1.0 };
    // a disturbed flat metric, random derivatives; one number in twenty is a zero of either sign
    let mut x = vec![0.0; np * IN];
    for p in 0..np { for f in 0..IN {
        let r = rnd();
        x[p * IN + f] = if f < 10 { [-1.0, 0., 0., 0., 1., 0., 0., 1., 0., 1.][f] + 0.2 * r } else { let z = rnd(); if z > 0.95 { 0.0 } else if z > 0.9 { -0.0 } else { 0.4 * r } };
    } }
    let xs: Vec<f64> = (0..IN).flat_map(|f| (0..np).map(move |p| (p, f))).map(|(p, f)| x[p * IN + f]).collect();
    for (name, a) in [("harmonic gauge, gamma0", [0.8, 0.0, 0.0, 0.5, 0.0, 0.0, 0.0]), ("damped wave gauge", [1.0, 0.3, 0.2, 0.5, 0.1, -0.2, 0.05])] {
        let on = [a[1] != 0.0, a[2] != 0.0];
        let lib_p = eq::GhParams { gamma0: a[0], mu_l: a[1], mu_s: a[2], exponent: a[3], velocity: [a[4], a[5], a[6]] };
        let rec = |share| trace(share, || rhs(|f| push(Node::Load(f as u32, [0; 3])), |i| push(Node::Arg(ARGS[i])), on).to_vec());
        let (once, plain) = (rec(true), rec(false));
        let order = once.depth_first();
        println!("GH, {name}: operations as written {}, shared {}: {:?}; alive at once: source order {}, depth first {}", plain.used().len(), order.len(), once.counts(&order), once.alive(&once.used()), once.alive(&order));
        let args = "const double gamma0 = prm[0], mu_l = prm[1], mu_s = prm[2], exponent = prm[3], v0 = prm[4], v1 = prm[5], v2 = prm[6];";
        let text = |lanes: usize| {
            let body = once.c(&order, |f, _| if lanes == 1 { format!("in[p*{IN} + {f}]") } else { format!("*(const VU*)(in + {f}*np + p)") }, |f| if lanes == 1 { format!("out[p*{NF} + {f}]") } else { format!("*(VU*)(out + {f}*np + p)") });
            let types = if lanes == 1 { "typedef double Num;".to_string() } else { format!("#include <immintrin.h>\ntypedef double Num __attribute__((vector_size({0})));\ntypedef double VU __attribute__((vector_size({0}), aligned(8)));\nstatic inline Num sqrt(Num x) {{ return {1}(x); }}\nstatic inline Num gh_ln(Num x) {{ Num r; for (int i = 0; i < {lanes}; i++) r[i] = gh_ln(x[i]); return r; }}", lanes * 8, if lanes == 4 { "_mm256_sqrt_pd" } else { "_mm512_sqrt_pd" }) };
            format!("{cuda}{ln}\n{types}\nextern \"C\" void rows(const double* __restrict__ in, double* __restrict__ out, long np, const double* prm) {{\n{args}\nfor (long p = 0; p < np; p += {lanes}) {{\n{body}}}}}\n")
        };
        let by_hand = format!("{cuda}{kernel}\nextern \"C\" void rows(const double* __restrict__ in, double* __restrict__ out, long np, const double* prm) {{ for (long p = 0; p < np; p++) {{ const double* x = in + p*{IN}; gh_rhs_point(x, (const double (*)[10])(x + 24), (const double (*)[10])(x + 54), (const double (*)[10])(x + 114), (const double (*)[4])(x + 144), prm, out + p*{NF}); }} }}\n");
        let tag = on[0] as u8;
        let c = [("the hand-written kernel's text, g++", false, compile(&by_hand, &format!("gh_hand{tag}"), &[])), ("recorded C, scalar", false, compile(&text(1), &format!("gh_c1_{tag}"), &[])), ("recorded C, 4 lanes (AVX2)", true, compile(&text(4), &format!("gh_c4_{tag}"), &["-mavx2"])), ("recorded C, 8 lanes (AVX-512)", true, compile(&text(8), &format!("gh_c8_{tag}"), &["-mavx512f", "-mavx512dq"]))];
        let library = |out: &mut [f64]| for p in 0..np {
            let x = &x[p * IN..(p + 1) * IN];
            let a10 = |i: usize| -> [f64; 10] { x[i..i + 10].try_into().unwrap() };
            let d = eq::GhDerivs { dg: [a10(24), a10(34), a10(44)], ddg: [a10(54), a10(64), a10(74), a10(84), a10(94), a10(104)], dq: [a10(114), a10(124), a10(134)], dh: [0, 1, 2].map(|i| x[144 + 4 * i..148 + 4 * i].try_into().unwrap()) };
            out[p * NF..(p + 1) * NF].copy_from_slice(&eq::rhs_point(&x[..NF], &d, &lib_p));
        };
        let generic = |out: &mut [f64]| for p in 0..np { let x = &x[p * IN..(p + 1) * IN]; out[p * NF..(p + 1) * NF].copy_from_slice(&rhs(|f| x[f], |i| a[i], on)); };
        let mut want = vec![0.0; np * NF];
        library(&mut want);
        let mut times = vec![Vec::new(); 6];
        let names = ["library rhs_point", "generic text, f64", c[0].0, c[1].0, c[2].0, c[3].0];
        let mut wrong = vec![0; 6];
        for round in 0..11 { for k in 0..6 {
            let mut o = vec![0.0; np * NF];
            let t0 = super::lanes::cpu_time();
            for _ in 0..40 { match k { 0 => library(&mut o), 1 => generic(&mut o), _ => { let (_, f, r) = c[k - 2]; unsafe { r(if f { xs.as_ptr() } else { x.as_ptr() }, o.as_mut_ptr(), np as i64, a.as_ptr()) } } } std::hint::black_box(&mut o); }
            times[k].push((super::lanes::cpu_time() - t0) / (40 * np) as f64 * 1e9);
            if round == 0 { let f = k > 1 && c[k - 2].1; wrong[k] = (0..np * NF).filter(|&i| want[i].to_bits() != if f { o[(i % NF) * np + i / NF] } else { o[i] }.to_bits()).count(); }
        } }
        for k in 0..6 { times[k].sort_by(f64::total_cmp); println!("  {:38} {} of {} values differ from the library; ns per point {:7.1} {:7.1} {:7.1}", names[k], wrong[k], np * NF, times[k][0], times[k][5], times[k][10]); }
        // the hand-written kernel, for all numbers: the operations that lead to each result
        let sym = kernel.replace(ln, "");
        let main = format!("#include \"{AREA}/tape.h\"\n#define __device__ static\n#define __forceinline__ inline\n#define __constant__ static const\n#define sqrt rec_sqrt\n#define gh_ln rec_ln\ntypedef double real_double;\n#define double Num\n{sym}\nint main(int, char** v) {{ real_double x[{IN} + 7]; FILE* f = fopen(v[1], \"rb\"); if (fread(x, 8, {IN} + 7, f) != {IN} + 7) return 1; const char* names[7] = {{{}}};\nstatic Num in[{IN}], prm[8], out[{NF}]; for (int i = 0; i < {IN}; i++) in[i] = Num::load(i, 0, 0, 0, x[i]); for (int i = 0; i < 7; i++) prm[i] = Num::arg(names[i], x[{IN} + i]);\ngh_rhs_point(in, (const Num (*)[10])(in + 24), (const Num (*)[10])(in + 54), (const Num (*)[10])(in + 114), (const Num (*)[4])(in + 144), prm, out);\nfor (int i = 0; i < {NF}; i++) printf(\"%llx %llx\\n\", (unsigned long long)out[i].a, (unsigned long long)out[i].b); }}\n", ARGS.map(|s| format!("\"{s}\"")).join(", "));
        let exe = tape::build(&main, &format!("tape_gh{tag}"));
        let mut input = x[..IN].to_vec();
        input.extend(a);
        let card = tape::of_kernel(&exe, &input);
        let rust = tape::hashes(&once, |f, _| x[f as usize], |s| a[ARGS.iter().position(|n| *n == s).unwrap()]);
        println!("  all numbers: {} of {NF} results of the hand-written kernel come from the same operations as in the Rust text{}", card.iter().zip(&rust).filter(|(a, b)| a == b).count(), if card.len() == NF { "" } else { " (wrong length)" });
    }
}
