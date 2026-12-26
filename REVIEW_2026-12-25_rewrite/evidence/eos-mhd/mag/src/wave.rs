use numerical_relativity::hydro::eos::GammaLaw;
use numerical_relativity::hydro::fluid_options::FluidOptions;
use numerical_relativity::hydro::fluid_tree::FluidTree;
use numerical_relativity::hydro::mhd::{MhdParams, OuterPotential};
use numerical_relativity::mesh::refinement_tree::RefinedTree;
use numerical_relativity::spacetime::z4c::Z4cParams;
use numerical_relativity::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
/// A magnetised blob in gas at rest that sends its waves out: the fluid evolved, spacetime held flat. `n` points at spacing h.
fn start(n: usize, h: f64, how: OuterPotential) -> FluidTree {
    let mut t = RefinedTree::new(vec![vec![(Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld), [0.0; 3])]]).unwrap();
    t.fill_from_adm(|_| ([1.0, 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], 1.0, [0.0; 3]));
    let mut ft = FluidTree::new(t, FluidOptions::new(GammaLaw { gamma: 5.0 / 3.0 }, 1e-10), |_| [1.0, 0.0, 0.0, 0.0, 0.5], Z4cParams::default(), 0.1, true).unwrap();
    let mut p = MhdParams::new(1.5);
    p.outer = how;
    ft.enable_mhd(p, |x, _| {
        let r = |a: f64, b: f64, c: f64| (-((x[0] - a).powi(2) + (x[1] - b).powi(2) + (x[2] - c).powi(2)) / 0.08).exp();
        [0.05 * r(0.1, 0.2, 0.0), 0.0, 0.1 * r(0.15, -0.1, 0.05)]
    }).unwrap();
    ft
}
pub fn run() {
    let (n, h) = (17usize, 0.125);
    let dt = 0.25 * h;
    let hows = [OuterPotential::Extrapolate, OuterPotential::Gradient, OuterPotential::Fixed];
    let mut big = start(2 * n - 1, h, OuterPotential::Gradient);
    let mut small: Vec<FluidTree> = hows.iter().map(|w| start(n, h, *w)).collect();
    let l2 = |f: &numerical_relativity::hydro::fluid_cells::CellFluid, g: Option<&numerical_relativity::hydro::fluid_cells::CellFluid>, edge: Option<bool>| -> f64 {
        let nc = f.nc;
        let gh = f.ghost();
        (0..f.q.len()).filter(|&p| {
            let c = [p / (nc * nc), (p / nc) % nc, p % nc];
            let act = c.iter().all(|i| (gh..nc - gh).contains(i));
            let inner = c.iter().all(|i| (gh + 2..nc - gh - 2).contains(i));
            act && edge.is_none_or(|e| e != inner)
        }).map(|p| {
            let b = f.bc[p];
            let r = g.map_or([0.0; 3], |g| g.bc[g.cell_at(f.centre_of(p)).unwrap()]);
            (0..3).map(|k| (b[k] - r[k]).powi(2)).sum::<f64>()
        }).sum::<f64>().sqrt()
    };
    let b0 = l2(&small[0].fluids[0][0], None, None);
    println!("error of B against a box of twice the size, L2 over the active cells relative to the first field (in brackets: outside the two outermost layers)");
    for s in 1..=64 {
        big.step(dt).unwrap();
        for f in small.iter_mut() { f.step(dt).unwrap(); }
        if s % 16 == 0 {
            let line: Vec<String> = small.iter().zip(hows).map(|(f, w)| {
                let (a, b) = (&f.fluids[0][0], &big.fluids[0][0]);
                format!("{} {:.2e} ({:.2e})", w.name(), l2(a, Some(b), None) / b0, l2(a, Some(b), Some(false)) / b0)
            }).collect();
            println!("  t = {:.2}: {}; field left in the box {:.2e}", s as f64 * dt, line.join(", "), l2(&small[1].fluids[0][0], None, None) / b0);
        }
    }
}
