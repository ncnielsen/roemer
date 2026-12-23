//! Stage S2 run (docs/plan_shells.md, Section 6): one test, one grid.
//!
//! cargo run --release -p moving-excision --example shells -- <test> <variant: v0|v1|v2> <n_per_m> <t_end> <out_dir> [pulse amplitude]
//!
//! test: t1 shell alone; t2 shell + Cartesian grid at rest; t3 moving, peak speed 0.3; t4a, t4b the shell alone with its inner edge
//! at 2.2M and 3.0M (signals enter); t1in, t1out: t1 with the shell's
//! radii moved by a third of a spacing; t5a, t5b the hole at rest and the shell swinging at peak speed 0.05 and 0.3.
//! Writes <out_dir>/<test>_<variant>_n<n>.csv, one line per M, and with a pulse the shared points at 25M and 50M.

use moving_excision::kerr::Kerr;
use moving_excision::shell::{Params, Sim};
use std::io::Write;

fn main() {
    let a: Vec<String> = std::env::args().collect();
    assert!(a.len() >= 6, "usage: shells <t1|t2|t3|t4a|t4b|t5a|t5b> <v0|v1|v2> <n_per_m> <t_end> <out_dir> [pulse]");
    let (n, t_end): (usize, f64) = (a[3].parse().unwrap(), a[4].parse().unwrap());
    let pulse: f64 = a.get(6).map_or(0.0, |s| s.parse().unwrap());
    let mut p = Params { kerr: Kerr { m: 1.0, a: 0.7 }, n_per_m: n, half: 5.0, r_in: 1.3, r_cut: 2.0, r_out: 2.55, hole_amp: 0.0, shell_amp: 0.0, omega: 0.3, sigma_ko: 0.1, courant: 0.25, k_in: 5, cartesian: true, pulse_amp: pulse, sponge_w: 1.5, sponge_sigma: 20.0 };
    match a[2].as_str() {
        "v0" => {}
        "v1" => p.sigma_ko = 0.3,
        "v2" => p.k_in = 4,
        v => panic!("unknown variant {v}"),
    }
    match a[1].as_str() {
        "t1" => p.cartesian = false,
        // diagnostics of the odd grid: the whole shell moved inwards or outwards by a third of a spacing
        "t1in" | "t1out" => {
            let d = if a[1] == "t1in" { -1.0 } else { 1.0 } / (3.0 * n as f64);
            (p.cartesian, p.r_in, p.r_out) = (false, p.r_in + d, p.r_out + d);
        }
        "t2" => {}
        "t3" => (p.hole_amp, p.shell_amp) = (1.0, 1.0),
        "t4a" => (p.cartesian, p.r_in, p.r_cut, p.r_out) = (false, 2.2, 2.9, 3.45),
        "t4b" => (p.cartesian, p.r_in, p.r_cut, p.r_out) = (false, 3.0, 3.7, 4.25),
        // peak speeds 0.05 and 0.3
        "t5a" => p.shell_amp = 0.05 / 0.3,
        "t5b" => p.shell_amp = 1.0,
        t => panic!("unknown test {t}"),
    }
    // the thickness 1.25M is a multiple of h for n a multiple of 4
    assert!(n % 4 == 0);
    let out = std::path::PathBuf::from(&a[5]);
    std::fs::create_dir_all(&out).unwrap();
    let tag = format!("{}_{}_n{n}{}", a[1], a[2], if pulse != 0.0 { "_pulse" } else { "" });
    let mut s = Sim::new(p);
    s.refresh();
    let mut f = std::fs::File::create(out.join(format!("{tag}.csv"))).unwrap();
    writeln!(f, "# {tag}: shell 6 x {}^2 x {}, Cartesian {}^2 x {}, dt = {}", s.na, s.nr + 1, s.n, s.nz, s.dt).unwrap();
    writeln!(f, "t,energy,far,shell_max,out_max,uncovered,wall_s").unwrap();
    let start = std::time::Instant::now();
    let per = (1.0 / s.dt).round() as usize;
    let mut status = "completed";
    for m in 0..=t_end.round() as usize {
        if m > 0 {
            for _ in 0..per {
                s.step();
            }
        }
        let d = s.diag();
        writeln!(f, "{:.3},{:.6e},{:.6e},{:.6e},{:.6e},{},{:.1}", d.t, d.energy, d.far, d.shell_max, d.out_max, d.uncovered, start.elapsed().as_secs_f64()).unwrap();
        if pulse != 0.0 && (m == 25 || m == 50) {
            let b: Vec<u8> = s.common().iter().flat_map(|v| [v[0].to_le_bytes(), v[1].to_le_bytes()].concat()).collect();
            std::fs::write(out.join(format!("{tag}_t{m}.bin")), b).unwrap();
        }
        if !d.energy.is_finite() || d.out_max.max(d.shell_max) > 1e3 {
            status = "stopped: error above 1e3 or not finite";
            break;
        }
    }
    writeln!(f, "# {status} at t = {:.2}, wall {:.1} s", s.t, start.elapsed().as_secs_f64()).unwrap();
    eprintln!("{tag}: {status} at t = {:.2}, wall {:.1} s", s.t, start.elapsed().as_secs_f64());
}
