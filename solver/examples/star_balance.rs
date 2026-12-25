//! The balance of the TOV star at rest (K = 100, Γ = 2, ρ_c = 1.28e-3): the force that is left on the exact star in its exact
//! metric, for each reconstruction, with the metric at the cells' faces from two cells and from four
//! (`verification/side-by-side/star-at-rest/balance/PLAN.md`, check 4).
//!
//!     cargo run --release -p numerical-relativity --example star_balance
use numerical_relativity::hydro::eos::GammaLaw;
use numerical_relativity::hydro::fluid3d::{Fluid3d, Tov};
use numerical_relativity::hydro::fluid_options::FluidOptions;
use numerical_relativity::hydro::fluid_scheme::{FaceMetric, Reconstruction};
use numerical_relativity::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};

fn main() {
    let tov = Tov::solve(100.0, 2.0, 1.28e-3);
    let hs = [0.5, 0.25, 0.125];
    // the regions, from r to r
    let shells = [(0.0, 6.5), (0.0, 1.0), (1.0, 6.5)];
    // the last region: r < 6.5, and of the force only the components along axes on which the point is 1 or more from the star's
    // middle: there the density has its largest value along that axis, which a limiter cuts
    const AWAY: usize = 3;
    let kinds = [Reconstruction::Mc, Reconstruction::Ppm, Reconstruction::WenoZ, Reconstruction::Mp5];
    let faces = [FaceMetric::Mean, FaceMetric::FourPoint];
    // [kind][face][shell][h], and the same of the net outward force, which has a sign
    let mut rms = vec![[[[0.0; 3]; 4]; 2]; 4];
    let mut out = vec![[[[0.0; 3]; 4]; 2]; 4];
    for (l, h) in hs.into_iter().enumerate() {
        let n = (17.0 / h) as usize;
        let mut g = Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
        g.fill_from_adm(|x| tov.at(x).0);
        for (k, rec) in kinds.into_iter().enumerate() {
            for (f, face) in faces.into_iter().enumerate() {
                let opts = FluidOptions::new(GammaLaw { gamma: 2.0 }, 1e-10).with_reconstruction(rec).with_face_metric(face);
                let mut fluid = Fluid3d::new(&g, opts, |x| tov.at(x).1);
                let u = fluid.u.clone();
                let r = fluid.rhs(&u).expect("the rates");
                let x = |i: usize| (i as f64 - (n - 1) as f64 / 2.0) * h;
                let mut sums = [[0.0f64; 3]; 4];
                for (p, r) in r.iter().enumerate() {
                    let at = [x(p / (n * n)), x(p / n % n), x(p % n)];
                    let d = at.iter().map(|x| x * x).sum::<f64>().sqrt();
                    for (s, (a, b)) in sums.iter_mut().zip(shells) {
                        if d >= a && d < b {
                            s[0] += 1.0;
                            s[1] += r[1] * r[1] + r[2] * r[2] + r[3] * r[3];
                            s[2] += (0..3).map(|i| r[1 + i] * at[i]).sum::<f64>() / d;
                        }
                    }
                    if d < 6.5 {
                        sums[AWAY][0] += 1.0;
                        sums[AWAY][1] += (0..3).filter(|&i| at[i].abs() >= 1.0).map(|i| r[1 + i] * r[1 + i]).sum::<f64>();
                    }
                }
                for (s, v) in sums.iter().enumerate() {
                    rms[k][f][s][l] = (v[1] / v[0]).sqrt();
                    out[k][f][s][l] = v[2] / v[0];
                }
            }
        }
    }
    println!("The force left on the star at rest, |dS/dt|, root mean square; h = 0.5, 0.25, 0.125");
    let names = shells.iter().map(|(a, b)| format!("r = {a} to {b}")).chain(["r = 0 to 6.5, 1 or more from the middle along the force's axis (no mean outward)".into()]);
    for (s, name) in names.enumerate() {
        println!("\n{name}");
        for (k, rec) in kinds.iter().enumerate() {
            for (f, face) in faces.iter().enumerate() {
                let (e, m) = (rms[k][f][s], out[k][f][s]);
                let ratio = if f == 1 { format!("   four/two: {}", (0..3).map(|l| format!("{:.3}", e[l] / rms[k][0][s][l])).collect::<Vec<_>>().join(", ")) } else { String::new() };
                println!("  {:6} {:10}  {:.3e} {:.3e} {:.3e}  orders {:.2} {:.2}   mean outward {:+.2e} {:+.2e} {:+.2e}{ratio}", rec.name(), face.name(), e[0], e[1], e[2], (e[0] / e[1]).log2(), (e[1] / e[2]).log2(), m[0], m[1], m[2]);
            }
        }
    }
}
