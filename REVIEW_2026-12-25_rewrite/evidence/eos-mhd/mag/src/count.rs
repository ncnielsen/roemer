use numerical_relativity::hydro::eos::tabulated::{self as tb, Table};
use numerical_relativity::hydro::eos::{Eos, Tabulated};
use numerical_relativity::hydro::fluid3d::{Atmosphere, Metric};
use numerical_relativity::hydro::fluid_scheme::{FluidScheme, Reconstruction, Riemann};
use numerical_relativity::hydro::mhd::{block::Block, MhdParams, VMetric, COUNT, COUNTING, FAST};
use std::sync::atomic::Ordering::Relaxed;
/// One stage of the magnetised fluid on 24^3 active cells with a table: evaluations per face and cell, times.
pub fn run() {
    let t: &'static Table = Box::leak(Box::new(tb::synthetic(crate::table::model(), [200, 120, 40], 1e-2)));
    let eos = Eos::Tabulated(Tabulated::new(t, 1e-2, -1.0));
    for (name, scheme) in [("MC, HLLE", FluidScheme { reconstruction: Reconstruction::Mc, riemann: Riemann::Hlle, positivity: false }), ("WENO-Z, HLLE, positivity", FluidScheme { reconstruction: Reconstruction::WenoZ, riemann: Riemann::Hlle, positivity: true })] {
        let (n, g) = (24usize, scheme.ghost());
        let d = n + 2 * g;
        let (nc, nv) = (d * d * d, (d + 1).pow(3));
        let h = 1.0 / n as f64;
        let fl = [1.0, 0.0, 0.0, 1.0, 0.0, 1.0];
        let m = Metric { g: fl, gi: fl, sqrtg: 1.0, k: [0.0; 6], alpha: 1.0, beta: [0.0; 3], dalpha: [0.0; 3], dbeta: [[0.0; 3]; 3], dg: [[0.0; 6]; 3] };
        let cells = vec![m; nc];
        let verts = vec![VMetric { g: fl, sqrtg: 1.0, alpha: 1.0, beta: [0.0; 3] }; nv];
        let mut mag = vec![0.0; 4 * nv];
        for p in 0..nv {
            let c = [p / (d + 1).pow(2), (p / (d + 1)) % (d + 1), p % (d + 1)].map(|i| i as f64 * h);
            mag[2 * nv + p] = 0.01 * (3.0 * c[0]).sin() * (2.0 * c[1]).cos();
        }
        let b = Block { dims: [d; 3], lo: [g; 3], hi: [d - g; 3], h, cells: &cells, verts: &verts, scheme, xi: 1.0 };
        let bt = b.face_fields(&mag);
        let bc = b.cell_fields(&bt);
        let val = Atmosphere::default().valencia(&eos, 1e-10);
        let (mut q, mut u, mut ye, mut lt) = (vec![], vec![], vec![], vec![]);
        for p in 0..nc {
            let c = [p / (d * d), (p / d) % d, p % d].map(|i| i as f64 * h);
            let rho = 1e-3 * (1.0 + 0.5 * (4.0 * c[0] + c[1]).sin());
            let y = (5.0f64 * (1.0 + 0.5 * (3.0 * c[2]).cos())).ln();
            let z = 0.1 + 0.05 * c[1];
            let pr = [rho, 0.1 * (2.0 * c[1]).sin(), 0.05, -0.05 * c[0], t.pressure_at(rho, y, z)];
            u.push(val.with_state(z, y, z, y).to_cons_mhd(&m, &pr, &bc[p]));
            q.push(pr);
            ye.push(z);
            lt.push(y);
        }
        let lim = MhdParams::new(1.0);
        let recover = || (0..nc).map(|p| val.with_state(ye[p], 0.0, ye[p], 0.0).to_prim_mhd_t(&m, &u[p], &bc[p], &q[p], Some(&lim)).unwrap().0[0]).sum::<f64>();
        let rates = || b.rates(&val, &q, &bc, &bt, &u, &mag, &ye, &lt, 0.1);
        COUNTING.store(true, Relaxed);
        let get = || [COUNT[0].swap(0, Relaxed) as f64, COUNT[1].swap(0, Relaxed) as f64];
        get();
        recover();
        let r = get();
        let faces: f64 = 3.0 * (n + 1) as f64 * ((n + 6 - if g == 2 { 2 } else { 0 }) as f64).powi(2);
        FAST.store(false, Relaxed);
        let k0 = rates();
        let c0 = get();
        FAST.store(true, Relaxed);
        let k1 = rates();
        let c1 = get();
        COUNTING.store(false, Relaxed);
        let same = k0.0.iter().flatten().zip(k1.0.iter().flatten()).chain(k0.3.iter().zip(&k1.3)).chain(k0.1.iter().zip(&k1.1)).all(|(a, b)| a.to_bits() == b.to_bits());
        println!("{name}: recovery: inversions of the table per cell {:.1}; rates: evaluations {:.0} today, {:.0} with one state per side ({} faces computed about; per active cell {:.1} and {:.1}); results equal bit for bit: {same}", r[1] / nc as f64, c0[0], c1[0], faces, c0[0] / (n * n * n) as f64, c1[0] / (n * n * n) as f64);
        let mut ts = [vec![], vec![], vec![]];
        for _ in 0..7 {
            for (k, fast) in [(0, false), (1, true)] {
                FAST.store(fast, Relaxed);
                let t0 = std::time::Instant::now();
                std::hint::black_box(rates());
                ts[k].push(t0.elapsed().as_secs_f64() * 1e3);
            }
            let t0 = std::time::Instant::now();
            std::hint::black_box(recover());
            ts[2].push(t0.elapsed().as_secs_f64() * 1e3);
        }
        for v in ts.iter_mut() { v.sort_by(|a, b| a.total_cmp(b)); }
        println!("     ms (median, least, largest): rates today {:.0} ({:.0}-{:.0}), one state per side {:.0} ({:.0}-{:.0}), recovery {:.0} ({:.0}-{:.0}); ratio of the rates (least to least) {:.3}", ts[0][3], ts[0][0], ts[0][6], ts[1][3], ts[1][0], ts[1][6], ts[2][3], ts[2][0], ts[2][6], ts[1][0] / ts[0][0]);
    }
}
