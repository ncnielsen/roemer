//! Stage S3, first part (docs/plan_shells_s3_rest.md): one test, one grid.
//!
//! cargo run --release -p moving-excision --example shells_gh -- <test> <w0|w1|w2> <n_per_m> <t_end> <out_dir>
//!
//! test: e2 shell alone, spin 0; e3 spin 0.7; e4 spin 0.7, a kicked and an unkicked run side by side; e5 the control, e4 with the inner edge at 3.0M;
//! e6 shell and box, spin 0.7; e6s the same, spin 0; e6k e6 with a kicked twin.
//! Writes <out_dir>/<test>_<variant>_n<n>.csv, one line per M; `kick` is the RMS difference between the twins.

use moving_excision::gh_shell::{Cure, Params, Sim};
use std::io::Write;

fn main() {
    let a: Vec<String> = std::env::args().collect();
    assert!(a.len() == 6, "usage: shells_gh <e2|e3|e4|e5|e6|e6s|e6k> <w0|w1|w2> <n_per_m> <t_end> <out_dir>");
    let (n, t_end): (usize, f64) = (a[3].parse().unwrap(), a[4].parse().unwrap());
    assert!(n % 4 == 0, "the shell's thickness needs a multiple of 4");
    let cure = match a[2].as_str() {
        "w0" => Cure::W0,
        "w1" => Cure::W1,
        "w2" => Cure::W2,
        v => panic!("unknown variant {v}"),
    };
    let (spin, cart, twin) = match a[1].as_str() {
        "e2" => (0.0, false, false),
        "e3" => (0.7, false, false),
        "e4" | "e5" => (0.7, false, true),
        "e6" => (0.7, true, false),
        "e6s" => (0.0, true, false),
        "e6k" => (0.7, true, true),
        t => panic!("unknown test {t}"),
    };
    let mut p = Params::plan(spin, cure, n, cart);
    let control = a[1] == "e5";
    if control {
        (p.r_in, p.r_cut, p.r_out) = (3.0, 3.7, 4.25);
    }
    let out = std::path::PathBuf::from(&a[5]);
    std::fs::create_dir_all(&out).unwrap();
    let tag = format!("{}_{}_n{n}", a[1], a[2]);
    let mut s = Sim::new(p.clone());
    let mut k = twin.then(|| {
        let mut k = Sim::new(p);
        k.kick(1e-6);
        k
    });
    let mut f = std::fs::File::create(out.join(format!("{tag}.csv"))).unwrap();
    writeln!(f, "# {tag}: shell 6 x {}^2 x {}, box {}^2 x {}, dt = {}", s.na, s.nr + 1, s.n, s.nz, s.dt).unwrap();
    writeln!(f, "t,metric,constraint,shell_max,shell_max_r,box_max,edge,kick,wall_s").unwrap();
    let start = std::time::Instant::now();
    let per = (1.0 / s.dt).round() as usize;
    let mut status = "completed";
    for m in 0..=t_end.round() as usize {
        if m > 0 {
            for _ in 0..per {
                s.step();
                if let Some(k) = &mut k {
                    k.step();
                }
            }
        }
        let d = s.diag();
        let kd = k.as_ref().map_or(0.0, |k| s.difference(k));
        writeln!(f, "{:.3},{:.6e},{:.6e},{:.6e},{:.4},{:.6e},{:.6e},{:.6e},{:.1}", d.t, d.metric, d.constraint, d.shell_max, d.shell_max_r, d.box_max, d.edge, kd, start.elapsed().as_secs_f64()).unwrap();
        // rule H6; the control's edge lies where signals enter from the start
        if !(d.metric.is_finite() && d.constraint.is_finite()) || !(d.shell_max.max(d.box_max) <= 1.0) || !kd.is_finite() {
            status = "stopped: an error above 1 or not finite";
            break;
        }
        if d.edge < 0.0 && !control {
            status = "stopped: signals enter at the inner edge";
            break;
        }
    }
    writeln!(f, "# {status} at t = {:.2}, wall {:.1} s", s.t, start.elapsed().as_secs_f64()).unwrap();
    eprintln!("{tag}: {status} at t = {:.2}, wall {:.1} s", s.t, start.elapsed().as_secs_f64());
}
