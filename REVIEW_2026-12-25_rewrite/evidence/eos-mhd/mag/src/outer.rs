use numerical_relativity::hydro::eos::GammaLaw;
use numerical_relativity::hydro::fluid_cells::CellFluid;
use numerical_relativity::hydro::fluid_options::FluidOptions;
use numerical_relativity::hydro::fluid_tree::{extrapolate_mag, FluidTree};
use numerical_relativity::hydro::mhd::{MhdParams, OuterPotential};
use numerical_relativity::mesh::refinement_tree::RefinedTree;
use numerical_relativity::spacetime::z4c::Z4cParams;
use numerical_relativity::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};

/// Gas at rest on a box of n points and length 2, the potential the discrete gradient of phi (so B = 0 to round-off).
fn start(n: usize, phi: &dyn Fn([f64; 3]) -> f64) -> (FluidTree, f64, f64) {
    let h = 2.0 / (n - 1) as f64;
    let flat = ([1.0, 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], 1.0, [0.0; 3]);
    let mut t = RefinedTree::new(vec![vec![(Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld), [0.0; 3])]]).unwrap();
    t.fill_from_adm(|_| flat);
    let mut ft = FluidTree::new(t, FluidOptions::new(GammaLaw { gamma: 5.0 / 3.0 }, 1e-10), |_| [1.0, 0.0, 0.0, 0.0, 0.5], Z4cParams::default(), 0.1, true).unwrap();
    let dt = 0.25 * h;
    ft.enable_mhd(MhdParams::new(1.5), |_, _| [0.0; 3]).unwrap();
    let f = &mut ft.fluids[0][0];
    let nc = f.nc;
    let nv = (nc + 1).pow(3);
    for p in 0..nv {
        let c = [p / (nc + 1).pow(2), (p / (nc + 1)) % (nc + 1), p % (nc + 1)];
        for k in 0..3 {
            if c[k] < nc {
                let x = f.vertex_at(c, [0.0; 3]);
                let mut y = x;
                y[k] += h;
                f.mag[k * nv + p] = 1e-6 * (phi(y) - phi(x)) / h;
            }
        }
    }
    (ft, h, dt)
}
fn act(f: &CellFluid, p: usize, e: usize) -> bool {
    let (nc, g) = (f.nc, f.ghost());
    [p / (nc * nc), (p / nc) % nc, p % nc].iter().all(|i| (g + e..nc - g - e).contains(i))
}
/// largest |B| and sqrt(sum B^2 h^3), over the active cells, of the potential `mag`; the share of B^2 in the two outermost layers.
fn field(f: &CellFluid, mag: &[f64], h: f64) -> (f64, f64, f64) {
    let b = f.block();
    let bc = b.cell_fields(&b.face_fields(mag));
    let (mut m, mut s, mut e) = (0.0f64, 0.0, 0.0);
    for p in 0..bc.len() {
        if act(f, p, 0) {
            let q: f64 = bc[p].iter().map(|x| x * x).sum();
            m = m.max(q.sqrt());
            s += q;
            if !act(f, p, 2) {
                e += q;
            }
        }
    }
    (m * 1e6, (s * h * h * h).sqrt() * 1e6, e / s)
}
const HOW: [OuterPotential; 3] = [OuterPotential::Extrapolate, OuterPotential::Gradient, OuterPotential::Fixed];
pub fn run() {
    println!("rate of B at the first instant, amplitude of phi 1, wave cos(2x+1.5y+y+...) crossing the boundary");
    let wave = |x: [f64; 3]| (2.0 * x[0] + 1.5 * x[1] + 1.0 * x[2] + 0.4).cos();
    for how in &HOW[..2] {
        for n in [17, 33, 65] {
            let (mut ft, h, _) = start(n, &wave);
            let f = &mut ft.fluids[0][0];
            let (nc, g) = (f.nc, f.ghost());
            extrapolate_mag(&mut f.mag, nc, g, *how == OuterPotential::Gradient);
            let bt = f.face_fields();
            let ghost = bt.iter().flatten().fold(0.0f64, |m, x| m.max(x.abs())) * 1e6;
            f.refresh_fields();
            let k = f.block().rates(&f.val(), &f.q, &f.bc, &bt, &f.u, &f.mag, &f.ye, &f.temp, 0.25).1;
            let (m, l2, e) = field(f, &k, h);
            println!("  {:11} {n:3} points: largest B in the ghosts {ghost:.2e}; dB/dt in the active cells: largest {m:.2e}, L2 {l2:.2e}, share of the two outermost layers {e:.3}", how.name());
        }
    }
    println!("evolution: a Gaussian pulse of phi (width^2 0.08) to t = 3; field in units of phi");
    let pulse = |x: [f64; 3]| (-((x[0] - 0.15).powi(2) + (x[1] + 0.1).powi(2) + (x[2] - 0.05).powi(2)) / 0.08).exp();
    for how in HOW {
        for n in [17, 25, 33] {
            let (mut ft, h, dt) = start(n, &pulse);
            let f = &mut ft.fluids[0][0];
            let (nc, g) = (f.nc, f.ghost());
            f.refresh_fields();
            let (mut top, mut last) = ((0.0f64, 0.0f64), (0.0, 0.0, 0.0));
            let steps = (3.0 / dt).round() as usize;
            for s in 1..=steps {
                let m0 = f.mag.clone();
                for (a, b) in [(0.0, 1.0), (0.75, 0.25), (1.0 / 3.0, 2.0 / 3.0)] {
                    let bt = f.face_fields();
                    f.refresh_fields();
                    let k = f.block().rates(&f.val(), &f.q, &f.bc, &bt, &f.u, &f.mag, &f.ye, &f.temp, dt / h).1;
                    for i in 0..m0.len() {
                        f.mag[i] = a * m0[i] + b * (f.mag[i] + dt * k[i]);
                    }
                    if how != OuterPotential::Fixed {
                        extrapolate_mag(&mut f.mag, nc, g, how == OuterPotential::Gradient);
                    }
                }
                if s % 8 == 0 || s == steps {
                    last = field(f, &f.mag, h);
                    top = (top.0.max(last.0), top.1.max(last.1));
                }
            }
            println!("  {:11} {n:3} points: largest |B| {:.2e}, largest L2 {:.2e}; at t = 3: |B| {:.2e}, L2 {:.2e}, share of the two outermost layers {:.2}", how.name(), top.0, top.1, last.0, last.1, last.2);
        }
    }
}
