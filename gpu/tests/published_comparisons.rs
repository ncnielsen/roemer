//! Passed comparisons with papers whose runs are made by programs of `gpu/examples`, kept as tests.
//!
//! - Gas with a radial magnetic field falling into a black hole: Mösta et al. 2014, arXiv:1304.5544, Sec. 5.7 (check 4 of
//!   `verification/new-checks-0.16b`). A short run on the processor in a smaller box, and the comparison itself on a card.
//! - The growth of a Proca field around a rotating hole: Dolan 2018, arXiv:1806.01604, Table I (`benchmarks/superradiance`). The rate from the runs on
//!   record, and the comparison itself on a card.
//!
//! `cargo test --release -p roemer-gpu --test published_comparisons` (with `-- --ignored --nocapture`: the long ones, on a card)

#[path = "../examples/shared/infall.rs"]
mod infall;

use infall::{Infall, SIDE};
use roemer_gpu::GpuFluidTree;
use std::path::{Path, PathBuf};

/// The paper's largest error of the density outside r = 2M at 100M: field strength, cells across 11M, error.
const RUN_C: (f64, usize, f64) = (11.39, 100, 7.42e-2);
const RUN_D: (f64, usize, f64) = (11.39, 150, 3.92e-2);
const RUN_F: (f64, usize, f64) = (5.7, 100, 2.21e-2);

fn order(coarse: f64, fine: f64) -> f64 {
    (coarse / fine).ln() / 1.5f64.ln()
}

/// A stand-in on the processor: the runs C and D to 0.5M, at the paper's spacings, in a box of 4.4M a side that holds the upper half of the horizon, beside
/// which the error is largest. The bounds are the paper's. The order, at least 1.5 as in the comparison, is that of the mean error: so early the largest
/// error is still that of the first moments beside the horizon, and falls with order 0.6 only (from 5M on with 1.7 to 2.0, as in the comparison).
#[test]
fn magnetised_infall_stays_within_the_papers_errors() {
    let error = |(b0, cells, _): (f64, usize, f64)| {
        let clock = std::time::Instant::now();
        let mut flow = Infall::new(b0, 0.4 * SIDE, 2 * cells / 5, 0.5);
        for _ in 0..flow.per_output {
            flow.fluid.step(flow.dt).unwrap();
        }
        let e = flow.errors();
        println!("B0 = {b0}, 11M/{cells}: density {:.4e} at r = {:.2}M, mean {:.2e}, field {:.2e} ({:.0} s)", e.worst, e.at, e.mean, e.field, clock.elapsed().as_secs_f64());
        (e.worst, e.mean)
    };
    let (c, d) = (error(RUN_C), error(RUN_D));
    println!("order of the mean error {:.2}, of the largest {:.2}", order(c.1, d.1), order(c.0, d.0));
    assert!(c.0 <= RUN_C.2 && d.0 <= RUN_D.2, "{c:?}, {d:?}");
    assert!(order(c.1, d.1) >= 1.5, "order {}", order(c.1, d.1));
}

/// The comparison itself, with its criteria.
#[test]
#[ignore = "about 25 minutes on an RTX 4090 (three runs to 100M)"]
fn magnetised_infall_of_moesta_and_others_on_a_card() {
    assert!(roemer_gpu::gpu_available(), "this comparison needs a graphics card");
    let error = |(b0, cells, _): (f64, usize, f64)| {
        let mut flow = Infall::new(b0, SIDE, cells, 100.0);
        let mut card = GpuFluidTree::new(&flow.fluid).unwrap();
        for _ in 0..flow.per_output {
            card.step(flow.dt).unwrap();
        }
        card.download_into(&mut flow.fluid).unwrap();
        let e = flow.errors();
        println!("B0 = {b0}, 11M/{cells}: density {:.4e} at r = {:.2}M, field {:.2e}", e.worst, e.at, e.field);
        e.worst
    };
    let [c, d, f] = [RUN_C, RUN_D, RUN_F].map(|run| (error(run), run.2));
    println!("order {:.2}", order(c.0, d.0));
    for (ours, paper) in [c, d, f] {
        assert!(ours <= paper, "{ours} against {paper}");
    }
    assert!(order(c.0, d.0) >= 1.5, "order {}", order(c.0, d.0));
}

/// Dolan 2018, Table I, spin 0.99M and Mμ = 0.4: growth rate and frequency, and the criteria (5 % and 0.5 %).
const GROWTH: (f64, f64) = (2.36943e-4, 0.05);
const FREQUENCY: (f64, f64) = (0.35920565, 0.005);

/// The slope of the straight line through (x, y).
fn slope(points: &[(f64, f64)]) -> f64 {
    let n = points.len() as f64;
    let (mx, my) = (points.iter().map(|p| p.0).sum::<f64>() / n, points.iter().map(|p| p.1).sum::<f64>() / n);
    points.iter().map(|p| (p.0 - mx) * (p.1 - my)).sum::<f64>() / points.iter().map(|p| (p.0 - mx).powi(2)).sum::<f64>()
}

/// (growth rate, frequency) of an output of `gpu/examples/superradiance.rs` as `benchmarks/superradiance/growth_rate.py` measures them: half the slope of
/// the energy's logarithm, and the slope of the amplitude's unwrapped phase, over the whole run of 400M.
fn growth_and_frequency(csv: &Path) -> (f64, f64) {
    let text = std::fs::read_to_string(csv).unwrap_or_else(|e| panic!("{}: {e}", csv.display()));
    let rows: Vec<Vec<f64>> = text.lines().skip(1).filter(|l| !l.is_empty()).map(|l| l.split(',').map(|v| v.parse().unwrap()).collect()).collect();
    assert!((rows.last().unwrap()[0] - 400.0).abs() < 1e-6, "{} does not reach 400M", csv.display());
    let energy: Vec<(f64, f64)> = rows.iter().map(|r| (r[0], r[1].ln())).collect();
    let mut phase: Vec<(f64, f64)> = Vec::new();
    for r in &rows {
        let p = r[5].atan2(r[4]);
        let last = phase.last().map_or(p, |l| l.1);
        let turn = std::f64::consts::TAU;
        phase.push((r[0], last + (p - last) - turn * ((p - last) / turn).round()));
    }
    (0.5 * slope(&energy), slope(&phase).abs())
}

fn meets_dolan(csv: &Path) {
    let (growth, frequency) = growth_and_frequency(csv);
    let (dg, df) = (growth / GROWTH.0 - 1.0, frequency / FREQUENCY.0 - 1.0);
    println!("{}: growth rate {growth:.4e} ({:+.2} %), frequency {frequency:.6} ({:+.4} %)", csv.display(), 100.0 * dg, 100.0 * df);
    assert!(dg.abs() <= GROWTH.1, "growth rate {growth:e}");
    assert!(df.abs() <= FREQUENCY.1, "frequency {frequency}");
}

fn repository() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("..")
}

/// The two runs on record. This guards the measure and the record, not the program: that is the test below.
#[test]
fn superradiance_on_record_grows_as_published() {
    let folder = repository().join("benchmarks/superradiance");
    if !folder.exists() {
        println!("skipped: the records are not beside the published crate");
        return;
    }
    for run in ["v1_f_h05_n101.csv", "v2_f_h05_n121.csv"] {
        meets_dolan(&folder.join(run));
    }
}

/// The comparison itself: the run `v1_f_h05_n101` of `benchmarks/superradiance/README.md`, made again.
#[test]
#[ignore = "about 2.7 hours on an RTX 4090"]
fn superradiance_of_dolan_on_a_card() {
    assert!(roemer_gpu::gpu_available(), "this comparison needs a graphics card");
    let folder = std::env::temp_dir().join(format!("roemer_superradiance_{}", std::process::id()));
    std::fs::create_dir_all(&folder).unwrap();
    let csv = folder.join("v1.csv");
    let mut cargo = std::process::Command::new(env!("CARGO"));
    cargo.args(["run", "--release", "--manifest-path", concat!(env!("CARGO_MANIFEST_DIR"), "/Cargo.toml"), "--example", "superradiance"]);
    if cfg!(feature = "hip") {
        cargo.args(["--features", "hip"]);
    }
    cargo.arg("--").arg(&csv).args("0.99 0.4 0.05 101 5 400 0.90 0.5 0.8".split(' ')).env("SR_FILTER", "0.3592,80,480");
    assert!(cargo.status().unwrap().success());
    meets_dolan(&csv);
    let _ = std::fs::remove_dir_all(&folder);
}
