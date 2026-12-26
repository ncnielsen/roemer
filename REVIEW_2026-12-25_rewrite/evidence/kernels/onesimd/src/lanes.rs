//! The recorded statements in lanes: C with g++'s vector types, Rust with intrinsics.
use super::emit::*;
use super::real::*;
use std::time::Instant;
const F: usize = 22;
/// The recorded statements in C with `lanes` numbers per variable, the state field-major or point-major.
pub fn c_lanes(t: &Traced, order: &[u32], lanes: usize, field_major: bool) -> String {
    let off = |o: [i8; 3]| { let mut s = String::new(); for (a, n) in o.iter().zip(["sx", "sy", "1"]) { if *a != 0 { s += &format!(" {} {}*{n}", if *a < 0 { "-" } else { "+" }, a.abs()); } } s };
    let body = t.c(order, |f, o| if field_major { format!("LOAD(u + {f}*np + p{})", off(o)) } else { format!("GATHER(u + (p{})*22 + {f})", off(o)) }, |f| format!("V r{f}"));
    let body = body.replace("const Num", "const V").replace("const Mask", "const M");
    let stores: String = (0..F).map(|f| if field_major { format!("    STORE(r + {f}*np + p, r{f});\n") } else { format!("    SCATTER(r + p*22 + {f}, r{f});\n") }).collect();
    let head = if lanes == 1 {
        "typedef double V; typedef bool M;\n#define LOAD(q) (*(q))\n#define GATHER(q) (*(q))\n#define STORE(q, x) (*(q) = (x))\n#define SCATTER(q, x) (*(q) = (x))\n#define fmax std::fmax\n#define OR ||\n".to_string()
    } else {
        let idx = |f: &dyn Fn(usize) -> String| (0..lanes).map(f).collect::<Vec<_>>().join(" ");
        format!("typedef double V __attribute__((vector_size({b}))); typedef double U __attribute__((vector_size({b}), aligned(8))); typedef long long M __attribute__((vector_size({b})));\n#define LOAD(q) (*(const U*)(q))\n#define GATHER(q) (V{{{}}})\n#define STORE(q, x) (*(U*)(q) = (x))\n#define SCATTER(q, x) do {{ {} }} while (0)\nstatic inline V vmax(V a, V b) {{ M n = a != a; V m = b > a ? b : a; return n ? b : m; }}\n#define fmax(a, b) vmax(a, V{{}} + (b))\n#define OR |\n",
            (0..lanes).map(|k| format!("(q)[{}]", 22 * k)).collect::<Vec<_>>().join(", "), idx(&|k| format!("(q)[{}] = (x)[{k}];", 22 * k)), b = 8 * lanes)
    };
    format!("#include <cmath>\nusing std::sqrt;\n{head}extern \"C\" void rows(const double* __restrict__ u, double* __restrict__ r, long n, long x0, long x1, double h, double eps, double kappa1, double kappa2, double eta, double chi_floor) {{\n  const long np = n*n*n, sx = n*n, sy = n;\n  for (long ix = x0; ix < x1; ix++) for (long iy = 3; iy < n - 3; iy++) for (long i = 3; i < n - 3; i += {lanes}) {{\n    const long iz = i < n - 3 - {lanes} ? i : n - 3 - {lanes}, p = (ix*n + iy)*n + iz;\n{}{stores}  }}\n}}\n", body.replace("||", "OR"))
}
/// The recorded statements in Rust, four lanes, with the feature on the function.
pub fn rust_lanes(t: &Traced, order: &[u32], field_major: bool) -> String {
    let name = |i: u32| match t.nodes[i as usize] { Node::Const(b) => format!("c({:?})", f64::from_bits(b)), Node::Arg(s) => format!("c({s})"), _ => format!("t{i}") };
    let mut s = String::from("use std::arch::x86_64::*;\n#[target_feature(enable = \"avx2\")] #[inline] fn c(x: f64) -> __m256d { _mm256_set1_pd(x) }\n#[unsafe(no_mangle)]\n#[target_feature(enable = \"avx2\")]\n#[allow(non_snake_case, unused_parens)]\npub unsafe extern \"C\" fn rows(u: *const f64, r: *mut f64, n: isize, x0: isize, x1: isize, h: f64, eps: f64, kappa1: f64, kappa2: f64, eta: f64, chi_floor: f64) { unsafe {\n let (np, sx, sy) = (n*n*n, n*n, n);\n for ix in x0..x1 { for iy in 3..n-3 { let mut i = 3; while i < n - 3 { let p = (ix*n + iy)*n + i.min(n - 7);\n");
    for &i in order {
        let e = match t.nodes[i as usize] {
            Node::Ln(_) => unreachable!(),
            Node::Const(_) | Node::Arg(_) => continue,
            Node::Load(f, o) if field_major => format!("_mm256_loadu_pd(u.offset({f}*np + p + ({})*sx + ({})*sy + ({})))", o[0], o[1], o[2]),
            Node::Load(f, o) => format!("{{ let q = u.offset((p + ({})*sx + ({})*sy + ({}))*22 + {f}); _mm256_set_pd(*q.add(66), *q.add(44), *q.add(22), *q) }}", o[0], o[1], o[2]),
            Node::Add(a, b) => format!("_mm256_add_pd({}, {})", name(a), name(b)), Node::Sub(a, b) => format!("_mm256_sub_pd({}, {})", name(a), name(b)),
            Node::Mul(a, b) => format!("_mm256_mul_pd({}, {})", name(a), name(b)), Node::Div(a, b) => format!("_mm256_div_pd({}, {})", name(a), name(b)),
            Node::Neg(a) => format!("_mm256_xor_pd({}, c(-0.0))", name(a)), Node::Sqrt(a) => format!("_mm256_sqrt_pd({})", name(a)), Node::Abs(a) => format!("_mm256_andnot_pd(c(-0.0), {})", name(a)),
            Node::Max(a, b) => { let (a, b) = (name(a), name(b)); format!("_mm256_blendv_pd(_mm256_max_pd({b}, {a}), {b}, _mm256_cmp_pd::<_CMP_UNORD_Q>({a}, {a}))") }
            Node::Ge(a, b) => format!("_mm256_cmp_pd::<_CMP_GE_OQ>({}, {})", name(a), name(b)), Node::Gt(a, b) => format!("_mm256_cmp_pd::<_CMP_GT_OQ>({}, {})", name(a), name(b)),
            Node::Ne(a, b) => format!("_mm256_cmp_pd::<_CMP_NEQ_UQ>({}, {})", name(a), name(b)), Node::Or(a, b) => format!("_mm256_or_pd({}, {})", name(a), name(b)),
            Node::Sel(m, a, b) => format!("_mm256_blendv_pd({}, {}, {})", name(b), name(a), name(m)),
        };
        s += &format!("let t{i} = {e};\n");
    }
    for (f, &o) in t.out.iter().enumerate() {
        s += &if field_major { format!("_mm256_storeu_pd(r.offset({f}*np + p), {});\n", name(o)) } else { format!("{{ let mut a = [0.0; 4]; _mm256_storeu_pd(a.as_mut_ptr(), {}); for k in 0..4 {{ *r.offset((p + k as isize)*22 + {f}) = a[k]; }} }}\n", name(o)) };
    }
    s + "i += 4; } } } } }\n"
}
unsafe extern "C" { fn dlopen(n: *const std::ffi::c_char, f: i32) -> *mut std::ffi::c_void; fn dlsym(h: *mut std::ffi::c_void, n: *const std::ffi::c_char) -> *mut std::ffi::c_void; }
pub type Rows = unsafe extern "C" fn(*const f64, *mut f64, i64, i64, i64, f64, f64, f64, f64, f64, f64);
pub fn compile(src: &str, name: &str, ext: &str, cmd: &[&str]) -> (Rows, f64) {
    let dir = std::path::Path::new("<SCRATCH>/areas/kernels/tmp");
    let (c, so) = (dir.join(format!("{name}.{ext}")), dir.join(format!("{name}.so")));
    std::fs::write(&c, src).unwrap();
    let t = Instant::now();
    assert!(std::process::Command::new(cmd[0]).args(&cmd[1..]).arg("-o").arg(&so).arg(&c).status().unwrap().success());
    let s = t.elapsed().as_secs_f64();
    let p = std::ffi::CString::new(so.to_str().unwrap()).unwrap();
    unsafe { let h = dlopen(p.as_ptr(), 2); assert!(!h.is_null()); let f = dlsym(h, c"rows".as_ptr()); assert!(!f.is_null()); (std::mem::transmute::<*mut std::ffi::c_void, Rows>(f), s) }
}

/// Processor time of this thread, in seconds (the machine is shared: the time on the clock counts the others' work).
pub fn cpu_time() -> f64 {
    #[repr(C)] struct T { s: i64, n: i64 }
    unsafe extern "C" { fn clock_gettime(c: i32, t: *mut T) -> i32; }
    let mut t = T { s: 0, n: 0 };
    unsafe { clock_gettime(3, &mut t) }; // CLOCK_THREAD_CPUTIME_ID
    t.s as f64 + 1e-9 * t.n as f64
}

/// The library's own right-hand side, copied into a crate built with the project's release profile (areas/kernels/libcopy).
pub struct Copy { grid: *mut u8, rhs: unsafe extern "C" fn(*const u8, f64, f64, f64, f64) -> *mut u8, take: unsafe extern "C" fn(*mut u8, *mut f64, usize), len: usize }
#[allow(dead_code)]
impl Copy {
    pub fn open(path: &str, u: &[f64], n: usize, h: f64) -> Self {
        let p = std::ffi::CString::new(path).unwrap();
        unsafe {
            let l = dlopen(p.as_ptr(), 2);
            assert!(!l.is_null(), "{path}");
            let new: unsafe extern "C" fn(*const f64, usize, f64) -> *mut u8 = std::mem::transmute(dlsym(l, c"lib_new".as_ptr()));
            Self { grid: new(u.as_ptr(), n, h), rhs: std::mem::transmute(dlsym(l, c"lib_rhs".as_ptr())), take: std::mem::transmute(dlsym(l, c"lib_take".as_ptr())), len: u.len() }
        }
    }
    pub fn time(&self, eps: f64, k1: f64, k2: f64, eta: f64, out: &mut [f64]) -> f64 {
        assert_eq!(out.len(), self.len);
        unsafe { let t = cpu_time(); let r = (self.rhs)(self.grid, eps, k1, k2, eta); let s = cpu_time() - t; (self.take)(r, out.as_mut_ptr(), self.len); s }
    }
}
