//! Check 4 of `verification/new-checks-0.16b`: gas with a radial magnetic field falling into a black hole (Mösta et al. 2014, arXiv:1304.5544,
//! Sec. 5.7). Prints the largest error of the density outside the horizon; judges nothing (that is `judge.py`).
//!
//!     new_checks_flow B0 CELLS T_END EVERY [processor]
//!
//! A box of 11M a side with CELLS cells along each (100: 0.11M, 150: 0.0733M); the start data and the measure are in `shared/infall.rs`.
#[path = "shared/infall.rs"]
mod infall;

use infall::{Infall, SIDE};
use roemer_gpu::GpuFluidTree;

fn row(flow: &Infall, t: f64) {
    let e = flow.errors();
    println!("{t},{:.8e},{:.4},{:.8e},{:.8e},{}", e.worst, e.at, e.mean, e.field, flow.fluid.strong_field_resets());
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    assert!(a.len() >= 4, "see the head of gpu/examples/new_checks_flow.rs");
    let number = |i: usize| a[i].parse::<f64>().unwrap();
    let (b0, cells, t_end, every) = (number(0), number(1) as usize, number(2), number(3));
    let mut flow = Infall::new(b0, SIDE, cells, every);
    println!("t,max_error,at_r,mean_error,max_field_error,resets");
    row(&flow, 0.0);
    let mut card = if a.get(4).is_some_and(|s| s == "processor") { None } else { Some(GpuFluidTree::new(&flow.fluid).expect("a graphics card")) };
    for k in 1..=(t_end / every).round() as usize {
        for s in 0..flow.per_output {
            let r = match &mut card {
                Some(g) => g.step(flow.dt).map_err(|e| e.to_string()),
                None => flow.fluid.step(flow.dt).map_err(|e| e.to_string()),
            };
            if let Err(e) = r {
                println!("# stopped at t = {}: {}", ((k - 1) * flow.per_output + s) as f64 * flow.dt, e.replace('\n', " "));
                return;
            }
        }
        if let Some(g) = &card {
            g.download_into(&mut flow.fluid).expect("the state");
        }
        row(&flow, k as f64 * every);
    }
}
