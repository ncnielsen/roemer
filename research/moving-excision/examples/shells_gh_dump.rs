//! Diagnostic, no mark: E3's hole (spin 0.7, W1, shell alone), the error of g_ab at every shell point at chosen times.
//! cargo run --release -p moving-excision --example shells_gh_dump -- <n_per_m> <out_dir> <t1> [t2 ...]
//! Writes <out_dir>/dump_n<n>_t<t>.bin: 14 doubles a point (x, y, z, volume weight, ten components).

use moving_excision::gh_shell::{Cure, Params, Sim};

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let n: usize = a[1].parse().unwrap();
    std::fs::create_dir_all(&a[2]).unwrap();
    let mut s = Sim::new(Params::plan(0.7, Cure::W1, n, false));
    let start = std::time::Instant::now();
    for t in &a[3..] {
        let end: f64 = t.parse().unwrap();
        while s.t < end - 1e-9 {
            s.step();
        }
        let b: Vec<u8> = s.shell_errors().iter().flatten().flat_map(|v| v.to_le_bytes()).collect();
        std::fs::write(format!("{}/dump_n{n}_t{t}.bin", a[2]), b).unwrap();
        println!("n {n} t {t}: metric {:.4e}, wall {:.0} s", s.diag().metric, start.elapsed().as_secs_f64());
    }
}
