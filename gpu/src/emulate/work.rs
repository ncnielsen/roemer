//! How often each thread of a kernel goes round the loops whose length depends on the cell, for the tests that ask how uneven the
//! work of a star is. The counters are put into the text here, so the kernels themselves know nothing of them.

use std::cell::{Cell, RefCell};

/// Counted: rounds of the recovery without a field; its pressure function's values with one, and with a table; the closure's values;
/// steps of M1's solve; steps of the weak equilibrium.
pub const KINDS: usize = 6;
pub const RECOVERY: [usize; 3] = [0, 1, 2];
pub const CLOSURE: usize = 3;
pub const NEWTON: usize = 4;

/// One launch of a kernel: its arguments of type `double` in their order, and the counts of every thread.
pub struct Launch {
    pub kernel: String,
    pub numbers: Vec<f64>,
    pub counts: Vec<[u16; KINDS]>,
}

thread_local! {
    static WANTED: Cell<bool> = const { Cell::new(false) };
    static FOUND: RefCell<Vec<Launch>> = const { RefCell::new(Vec::new()) };
}

pub fn wanted() -> bool {
    WANTED.get()
}

/// Whether the kernels this thread compiles from now on count.
pub fn count(on: bool) {
    WANTED.set(on);
}

/// The launches of this thread's counting kernels since the last call.
pub fn taken() -> Vec<Launch> {
    FOUND.take()
}

/// Where each kind is counted: the text after which its counter stands.
const PLACES: [(&str, usize); KINDS] = [
    ("for (int it = 0; it < 100; it++) {\n        double e = tau + d + p;", 0),
    ("mh_pf(double gamma, int cold, double alt, double x, double d, double q, double r, double s, double t) {", 1),
    ("double eos_tb_resid(double x, double d, double r, double q, double ye) {", 2),
    ("const double* thin, const double* thick, double* mo) {", CLOSURE),
    ("for (int it = 0; it < iters; it++) {", NEWTON),
    ("for (int it = 0; it < M1_WEQ_ITER; it++) {", 5),
];

pub fn translate(src: &str, names: &[&str]) -> String {
    let mut src = src.to_string();
    for (place, kind) in PLACES {
        assert!(src.matches(place).count() <= 1, "{place}");
        src = src.replace(place, &format!("{place} nr_work[{kind}]++;"));
    }
    let mut code = super::translate(&src, names);
    for (name, types) in super::kernels(&src).into_iter().filter(|k| names.contains(&k.0.as_str())) {
        let numbers: Vec<String> = types.iter().enumerate().filter(|(_, t)| *t == "double").map(|(i, _)| format!("*(double*)a[{i}]")).collect();
        let head = format!("extern \"C\" void nr_launch_{name}(void** a, unsigned gx, unsigned gy, unsigned gz, unsigned bx, unsigned by, unsigned bz) {{");
        let (before, launcher) = code.split_once(&head).expect("a launcher");
        // the launcher, with a row of counts for each thread
        let launcher = launcher
            .replacen("    long long blocks = (long long)gx * gy * gz;", "    long long blocks = (long long)gx * gy * gz, each = (long long)bx * by * bz;\n    std::vector<unsigned short> rows(blocks * each * NR_KINDS);", 1)
            .replacen("            threadIdx = ", "            for (int k = 0; k < NR_KINDS; k++) nr_work[k] = 0;\n            threadIdx = ", 1)
            .replacen("        }\n    }\n}\n", &format!("            for (int k = 0; k < NR_KINDS; k++) rows[(b * each + t) * NR_KINDS + k] = nr_work[k];\n        }}\n    }}\n    double numbers[] = {{{}}};\n    nr_work_sink(\"{name}\", numbers, {}, rows.data(), blocks * each);\n}}\n", if numbers.is_empty() { "0.0".into() } else { numbers.join(", ") }, numbers.len()), 1);
        code = format!("{before}{head}{launcher}");
    }
    format!("#include <vector>\n#define NR_KINDS {KINDS}\nstatic thread_local unsigned short nr_work[NR_KINDS];\nextern \"C\" {{ void (*nr_work_sink)(const char*, const double*, long long, const unsigned short*, long long); }}\n{code}")
}

unsafe extern "C" fn sink(name: *const std::ffi::c_char, numbers: *const f64, n: i64, rows: *const [u16; KINDS], threads: i64) {
    // SAFETY: the launcher passes its own name, n numbers and a row for every thread
    let launch = unsafe {
        Launch {
            kernel: std::ffi::CStr::from_ptr(name).to_string_lossy().into_owned(),
            numbers: std::slice::from_raw_parts(numbers, n as usize).to_vec(),
            counts: std::slice::from_raw_parts(rows, threads as usize).to_vec(),
        }
    };
    if launch.counts.iter().flatten().any(|c| *c > 0) || launch.kernel == "m1_coef" {
        FOUND.with_borrow_mut(|f| f.push(launch));
    }
}

type Sink = unsafe extern "C" fn(*const std::ffi::c_char, *const f64, i64, *const [u16; KINDS], i64);

/// The library's counts come here, if it counts.
pub fn connect(l: &libloading::Library) {
    // SAFETY: the symbol is a pointer to such a function, written before any kernel of the library runs
    if let Ok(place) = unsafe { l.get::<*mut Sink>(b"nr_work_sink") } {
        unsafe { **place = sink };
    }
}
