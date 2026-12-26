// one case per 48 numbers: gamma_law, g6, K6, alpha, beta3, dalpha3, dbeta[i][k]9, dg[i][c]18, ... ; q5
use numerical_relativity::hydro::eos::{Eos, GammaLaw};
use numerical_relativity::hydro::fluid3d::{lower, Metric};
use numerical_relativity::spacetime::z4c::{det, inverse};
pub const NIN: usize = 1 + 6 + 6 + 1 + 3 + 3 + 9 + 18 + 5;
pub fn metric(c: &[f64]) -> Metric {
    let g: [f64; 6] = c[1..7].try_into().unwrap();
    Metric {
        g,
        gi: inverse(&g),
        sqrtg: det(&g).sqrt(),
        k: c[7..13].try_into().unwrap(),
        alpha: c[13],
        beta: c[14..17].try_into().unwrap(),
        dalpha: c[17..20].try_into().unwrap(),
        dbeta: std::array::from_fn(|i| std::array::from_fn(|k| c[20 + 3 * i + k])),
        dg: std::array::from_fn(|i| std::array::from_fn(|k| c[29 + 6 * i + k])),
    }
}
pub fn run(inp: &str, out: &str) {
    let d = super::read(inp);
    let mut o = Vec::new();
    for c in d.chunks(NIN) {
        let m = metric(c);
        let q: [f64; 5] = c[47..52].try_into().unwrap();
        let eos: Eos = GammaLaw { gamma: c[0] }.into();
        let val = numerical_relativity::hydro::fluid3d::Atmosphere::default().valencia(&eos, 1e-300);
        let u = val.to_cons(&m, &q);
        o.extend(u);
        for a in 0..3 {
            let (f, lm, lp) = val.flux(&m, &q, a);
            o.extend(f);
            o.push(lm);
            o.push(lp);
        }
        o.extend(val.source(&m, &q, &u));
        // stress-energy: the expressions of Fluid3d::stress_energy on a real grid with this constant metric
        use numerical_relativity::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
        let mut grid = Z4cGrid::new(9, 1.0, Z4cBoundary::Sommerfeld);
        let (g, k, al, be) = (m.g, m.k, m.alpha, m.beta);
        grid.fill_from_adm(|_| (g, k, al, be));
        let opts = || numerical_relativity::hydro::fluid_options::FluidOptions::new(eos, 1e-300);
        let f = numerical_relativity::hydro::fluid3d::Fluid3d::new(&grid, opts(), |_| q);
        let s = f.stress_energy()[f.idx(4, 4, 4)];
        o.push(s.rho);
        o.extend(s.s_i);
        o.extend(s.s_ij);
        o.push(s.s);
        let cf = numerical_relativity::hydro::fluid_cells::CellFluid::new(&grid, [0.0; 3], opts(), |_| q);
        let s = cf.stress_energy_points()[(4 * 9 + 4) * 9 + 4];
        o.push(s.rho);
        o.extend(s.s_i);
        o.extend(s.s_ij);
        o.push(s.s);
        let _ = lower(&m.g, [q[1], q[2], q[3]]);
    }
    super::write(out, &o);
}
