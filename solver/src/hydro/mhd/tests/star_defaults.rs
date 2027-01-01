//! The shock tubes with a field of verification/star-defaults-0.20 (its PLAN.md, test 3): tests 1, 2 and 3 of Balsara 2001
//! (ApJS 132, 83) against the exact states of Giacomazzo & Rezzolla 2006 (J. Fluid Mech. 562, 223, arXiv:gr-qc/0507102,
//! the tables of tests 1, 2 and 3). Run by hand as the tubes without a field
//! ([`crate::hydro::fluid_scheme`]'s `tests::star_defaults`). It asserts nothing: the plan's criteria are the judge's.

use super::*;

/// A tube: its name, Γ, B^x, the two states (ρ, p, B^y, B^z), the exact total pressure, v^x and B^y at the contact, the
/// density right of it, and how far right of the contact that density is read (None: the shell is too thin to read).
struct Tube {
    name: &'static str,
    gamma: f64,
    bx: f64,
    left: [f64; 4],
    right: [f64; 4],
    p_total: f64,
    v: f64,
    by: f64,
    rho_right: f64,
    read_at: Option<f64>,
}

const TUBES: [Tube; 3] = [
    Tube { name: "balsara_1", gamma: 2.0, bx: 0.5, left: [1.0, 1.0, 1.0, 0.0], right: [0.125, 0.1, -1.0, 0.0], p_total: 0.7062, v: 0.2555, by: -0.4285, rho_right: 0.2695, read_at: Some(0.02) },
    // the shell between the contact and the slow shock (speed 0.89, from the jump of D) is 0.085 wide at t = 0.4: its middle
    Tube { name: "balsara_2", gamma: 5.0 / 3.0, bx: 5.0, left: [1.0, 30.0, 6.0, 6.0], right: [1.0, 1.0, 0.7, 0.7], p_total: 22.84, v: 0.6770, by: 3.205, rho_right: 2.828, read_at: Some(0.043) },
    // here it is 0.011 wide, 9 cells of 800
    Tube { name: "balsara_3", gamma: 5.0 / 3.0, bx: 10.0, left: [1.0, 1000.0, 7.0, 7.0], right: [1.0, 0.1, 0.7, 0.7], p_total: 76.53, v: 0.9529, by: 4.670, rho_right: 10.10, read_at: None },
];

#[test]
#[ignore = "a study, run by hand"]
fn star_defaults_shocks_with_a_field() {
    let spec = std::env::var("NR_STAR_DEFAULTS").unwrap_or_else(|_| "mc 100".into());
    let (label, n) = spec.split_once(' ').expect("NR_STAR_DEFAULTS = \"reconstruction cells\"");
    let n: usize = n.parse().expect("the cells");
    let rec = label.strip_suffix("+positivity").unwrap_or(label);
    let reconstruction = crate::hydro::fluid_scheme::Reconstruction::parse(rec).expect("a reconstruction");
    let scheme = FluidScheme { reconstruction, positivity: rec != label, ..FluidScheme::default() };
    for t in &TUBES {
        let name = t.name;
        let run = std::panic::catch_unwind(|| {
            let h = 1.0 / n as f64;
            let prim = |x: [f64; 3]| {
                let s = if x[0] < 0.5 { t.left } else { t.right };
                [s[0], 0.0, 0.0, 0.0, s[1]]
            };
            // A_y = ∫ B^z, A_z = B^x y − ∫ B^y
            let along = |k: usize, x: f64| if x < 0.5 { t.left[k] * x } else { 0.5 * t.left[k] + t.right[k] * (x - 0.5) };
            let pot = |x: [f64; 3]| [0.0, along(3, x[0]), t.bx * x[1] - along(2, x[0])];
            let mut aoff = [[0.0; 3]; 3];
            aoff[1][2] = t.bx * h;
            let mut d = Domain::new([n, 1, 1], h, [0.0; 3], [false, true, true], aoff, Eos::GammaLaw(GammaLaw { gamma: t.gamma }), scheme, prim, pot);
            d.fill();
            d.run(0.4, 0.25);
            let b = d.fields();
            let (div, bmax) = d.divergence();
            let line: Vec<(f64, Prim5, Field3)> = d.line().iter().map(|&(x, p)| (x, d.q[p], b[p])).collect();
            (line, div * h / bmax)
        });
        let Ok((line, div)) = run else {
            println!("SHOCK {name} {label} {n} stopped 1");
            continue;
        };
        println!("SHOCK {name} {label} {n} stopped 0");
        let at = |x: f64| line.iter().min_by(|a, b| (a.0 - x).abs().total_cmp(&(b.0 - x).abs())).copied().unwrap();
        let contact = 0.5 + 0.4 * t.v;
        let (_, q, b) = at(contact);
        let (v2, b2) = (q[1] * q[1] + q[2] * q[2] + q[3] * q[3], b[0] * b[0] + b[1] * b[1] + b[2] * b[2]);
        let bv = b[0] * q[1] + b[1] * q[2] + b[2] * q[3];
        let p_total = q[4] + 0.5 * (b2 * (1.0 - v2) + bv * bv);
        println!("SHOCK {name} {label} {n} p_total_error {:.6e}", (p_total / t.p_total - 1.0).abs());
        println!("SHOCK {name} {label} {n} velocity_error {:.6e}", (q[1] / t.v - 1.0).abs());
        println!("SHOCK {name} {label} {n} by_error {:.6e}", (b[1] / t.by - 1.0).abs());
        if let Some(dx) = t.read_at {
            println!("SHOCK {name} {label} {n} density_error {:.6e}", (at(contact + dx).1[0] / t.rho_right - 1.0).abs());
        } else {
            let top = line.iter().filter(|c| c.0 > contact - 0.05).map(|c| c.1[0]).fold(0.0, f64::max);
            println!("SHOCK {name} {label} {n} shell_peak {:.6e}", top / t.rho_right);
        }
        println!("SHOCK {name} {label} {n} divergence {div:.3e}");
    }
}
