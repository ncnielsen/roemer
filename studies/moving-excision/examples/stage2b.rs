//! Stage 2b run: one closure, one motion, one spacing (stage 2a's runner with the grids M/12, M/16, M/24 and closure E4).
//!
//! cargo run --release -p moving-excision --example stage2b -- <closure: e1c|e4|…> <v: 0|0.3> <n_per_m> <t_end> <out_dir> [pulse amplitude]
//!
//! Writes <out_dir>/<closure>_v<v>_n<n>.csv (diagnostics every 1M) and <closure>_v<v>_n<n>_t<T>.bin at T = 50, 100,
//! 200 (ψ, P and the kind at the points shared by all grids, multiples of M/4, z ≥ 0; header: mx, mz, t; then for
//! i, j, k (k fastest) the triple ψ, P, kind). n_per_m must be a multiple of 4 (stage 2b uses 12, 16, 24).
//! Pulse amplitude 0 gives the stationary field alone (exact reference at every time); default 0.5 (the shell).
//! Set-up: Kerr a = 0.7, M = 1, box |x|, |y| ≤ 5M, 0 ≤ z ≤ 5M (mirror plane z = 0), excised sphere R_ex = 1.3M,
//! sponge in the outer 1.5M (rate 20 Σ_a s_a⁶), boundary layers outside the box, Gaussian shell 0.5 exp(−(R − 3)²/1²)(1 + 0.3 (x + y)/R) on the stationary field.

use moving_excision::kerr::Kerr;
use moving_excision::sim::{Closure, Params, Sim, Uncover};
use std::io::Write;
use std::time::Instant;

fn main() {
    let a: Vec<String> = std::env::args().collect();
    if a.len() < 6 {
        eprintln!("usage: stage2b <e1q|e1c|e1l|e3|e4|e4q|e4l|e4-bl|e4q-bl|e4l-bl|e4arc|e4arcq|e4arcl|e4arc0> <v> <n_per_m> <t_end> <out_dir> [pulse amplitude]");
        std::process::exit(2);
    }
    let closure = match a[1].as_str() {
        "e1q" => Closure::E1 { k: 3 },
        "e1c" => Closure::E1 { k: 4 },
        "e1l" => Closure::E1 { k: 2 },
        "e3" => Closure::E3,
        // E4 (judged): normal ∩ grid planes, bicubic in the planes, cubic along the normal; the rest are design trials
        "e4" => Closure::E4 { k: 4, planes: true, cubic: true },
        "e4q" => Closure::E4 { k: 3, planes: true, cubic: true },
        "e4l" => Closure::E4 { k: 2, planes: true, cubic: true },
        "e4-bl" => Closure::E4 { k: 4, planes: true, cubic: false },
        "e4q-bl" => Closure::E4 { k: 3, planes: true, cubic: false },
        "e4l-bl" => Closure::E4 { k: 2, planes: true, cubic: false },
        // the first design (equal steps along the normal from s₀, tricubic interpolation)
        "e4arc" => Closure::E4 { k: 4, planes: false, cubic: true },
        "e4arcq" => Closure::E4 { k: 3, planes: false, cubic: true },
        "e4arcl" => Closure::E4 { k: 2, planes: false, cubic: true },
        "e4arc0" => Closure::E4 { k: 1, planes: false, cubic: true },
        c => panic!("unknown closure {c}"),
    };
    let v: f64 = a[2].parse().unwrap();
    let n: usize = a[3].parse().unwrap();
    let t_end: f64 = a[4].parse().unwrap();
    let out = std::path::PathBuf::from(&a[5]);
    let (sigma_ko, r_ex, spin) = (0.1, 1.3, 0.7);
    let pulse: f64 = a.get(6).map(|s| s.parse().unwrap()).unwrap_or(0.5);
    assert!(n % 4 == 0, "n_per_m must be a multiple of 4");
    std::fs::create_dir_all(&out).unwrap();
    // the moving hole: x_c = A sin(ωt) with peak speed Aω = v, A = 1M
    let (amp, omega) = if v == 0.0 { (0.0, 0.0) } else { (1.0, v) };
    let p = Params {
        kerr: Kerr { m: 1.0, a: spin },
        n_per_m: n,
        common: 4,
        half: 5.0,
        r_ex,
        osc_amp: amp,
        osc_omega: omega,
        sigma_ko,
        courant: 0.25,
        closure,
        pulse_amp: pulse,
        pulse_r0: 3.0,
        pulse_w: 1.0,
        sponge_w: 1.5,
        sponge_sigma: 20.0,
        uncover: Uncover::Keep,
    };
    let tag = format!("{}_v{}_n{}", a[1], a[2], n);
    let mut sim = Sim::new(p);
    let speed = sim.max_speed_sum();
    let mut csv = std::fs::File::create(out.join(format!("{tag}.csv"))).unwrap();
    writeln!(csv, "# {tag}: grid {}^2 x {}, h = M/{n}, dt = {}, max over evolved points of sum_a |lambda_a| = {speed:.3} (dt * that / h = {:.3})", sim.n, sim.nz, sim.dt, 0.25 * speed).unwrap();
    writeln!(csv, "t,far_rms,far_max,far_rms_p,energy,out_max,out_psi_max,near_max,uncovered,fill_short,wall_s").unwrap();
    let start = Instant::now();
    let per_m = (1.0 / sim.dt).round() as usize;
    let total = (t_end / sim.dt).round() as usize;
    let snaps = [50usize, 100, 200];
    let mut status = "completed";
    for s in 0..=total {
        if s > 0 {
            sim.step();
        }
        if s % per_m == 0 {
            let d = sim.diag();
            writeln!(csv, "{:.4},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{},{},{:.1}", d.t, d.far_rms, d.far_max, d.far_rms_p, d.energy, d.out_max, d.out_psi_max, d.near_max, d.uncovered, d.fill_short, start.elapsed().as_secs_f64()).unwrap();
            csv.flush().unwrap();
            let tm = (d.t).round() as usize;
            if s % (per_m * 10) == 0 {
                eprintln!("{tag} t = {:.1} far_max {:.3e} out_max {:.3e} energy {:.3e} wall {:.0} s", d.t, d.far_max, d.out_max, d.energy, start.elapsed().as_secs_f64());
            }
            if snaps.contains(&tm) && (d.t - tm as f64).abs() < 1e-9 {
                let (mx, mz, vals) = sim.common();
                let mut f = std::fs::File::create(out.join(format!("{tag}_t{tm}.bin"))).unwrap();
                f.write_all(&(mx as f64).to_le_bytes()).unwrap();
                f.write_all(&(mz as f64).to_le_bytes()).unwrap();
                f.write_all(&d.t.to_le_bytes()).unwrap();
                for v in vals {
                    f.write_all(&f64::to_le_bytes(v)).unwrap();
                }
            }
            if !d.out_max.is_finite() || d.out_max > 1e3 {
                status = "stopped: error above 1e3 or not finite";
                break;
            }
        }
    }
    writeln!(csv, "# {status} at t = {:.2}, wall {:.1} s; E4: largest s0 at the last mask update {} h, ghosts without a full stencil {}", sim.t, start.elapsed().as_secs_f64(), sim.e4_s0_max, sim.e4_fail).unwrap();
    eprintln!("{tag}: {status} at t = {:.2}, wall {:.1} s (rhs {:.1} s, prepare {:.1} s, mask {:.1} s)", sim.t, start.elapsed().as_secs_f64(), sim.timing[0], sim.timing[1], sim.timing[2]);
}
