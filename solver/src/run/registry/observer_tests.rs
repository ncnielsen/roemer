use super::*;
use crate::mesh::refinement_tree::RefinedTree;
use crate::spacetime::z4c_grid::Z4cGrid;

type Metric = ([f64; 6], [f64; 6], f64, [f64; 3]);

/// Two bodies at ±`apart` about the centre, with a chain of boxes each inside two common boxes.
fn chains(apart: f64) -> RefinedTree {
    let centre = [1.0, 0.0, -2.0];
    let bodies = [[centre[0] - apart, 0.0, centre[2]], [centre[0] + apart, 0.0, centre[2]]];
    let mut r = RefinedTree::new(RefinedTree::puncture_layout(33, 17, 1.0, 4, 2, centre, &bodies)).unwrap();
    r.fill_from_adm(metric);
    r
}

/// A metric whose components and whose lapse are cubics of the place.
fn metric(x: [f64; 3]) -> Metric {
    ([1.0, 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], 2.0 + 1e-3 * (x[0] * x[0] * x[1] - x[2].powi(3)), [1e-2 * x[0], 0.0, 1e-3 * x[1] * x[2]])
}

fn view(r: &RefinedTree) -> View<'_> {
    View::new(Sampler::of_tree(r, r.levels[0][0].origin), &[], 0.5)
}

#[test]
fn every_place_counts_once() {
    for apart in [3.5, 1.0] {
        let r = chains(apart);
        let v = view(&r);
        println!("{apart}: {:?} boxes", r.levels.iter().map(|l| l.len()).collect::<Vec<_>>());
        assert_eq!((v.levels(), v.finest(), v.spacing(3), v.centre()), (4, 3, 0.125, [1.0, 0.0, -2.0]));
        let whole = 32f64.powi(3);
        assert!((v.total(|_| 1.0) / whole - 1.0).abs() < 1e-13, "{}", v.total(|_| 1.0));
        assert!((v.sum(0, |_| 1.0) / whole - 1.0).abs() < 1e-13);
        // a linear function: its value in the middle
        assert!((v.total(|p| p.x[0] + 3.0 * p.x[2]) / whole - (1.0 - 6.0)).abs() < 1e-12);
        // the boxes of a level do not overlap: near bodies have one box together
        let sides: Vec<f64> = r.levels[2].iter().map(|b| (b.grid.n() - 1) as f64 * v.spacing(2)).collect();
        if r.levels[2].len() == 2 {
            assert!((v.sum(2, |_| 1.0) - sides.iter().map(|w| w.powi(3)).sum::<f64>()).abs() < 1e-9, "{} {sides:?}", v.sum(2, |_| 1.0));
        }
        assert_eq!(r.levels[2].len(), if apart > 2.0 { 2 } else { 1 });
    }
}

#[test]
fn a_cubic_is_sampled_as_it_is() {
    let r = chains(3.5);
    let v = view(&r);
    for x in [[1.3, 0.2, -1.7], [4.51, 0.33, -2.2], [-9.4, 8.8, 3.1], [4.5, 0.0, -2.0]] {
        let got = [v.sample(x, |p| p.lapse).unwrap(), v.sample(x, |p| p.shift[2]).unwrap(), v.sample(x, |p| p.x[1]).unwrap()];
        let (_, _, alpha, beta) = metric(x);
        assert!((got[0] - alpha).abs() < 1e-11 && (got[1] - beta[2]).abs() < 1e-11 && (got[2] - x[1]).abs() < 1e-11, "{x:?}: {got:?}");
    }
    assert!(v.sample([17.0, 0.0, 0.0], |p| p.lapse).unwrap_err().to_string().contains("outside the grid"));
    let (sphere, values) = v.sphere(9.0, 8, |p| p.shift[0]).unwrap();
    // the mean of a linear function is its value at the centre
    let mean: f64 = sphere.nodes.iter().zip(&values).map(|(q, f)| q.weight * f).sum::<f64>() / (4.0 * std::f64::consts::PI);
    assert!((mean - 1e-2).abs() < 1e-13, "{mean}");
    assert!(v.sphere(-1.0, 8, |_| 0.0).is_err() && v.sphere(15.5, 8, |_| 0.0).is_err());
}

#[test]
fn the_largest_value_shows_a_value_that_is_none() {
    let mut r = chains(3.5);
    assert_eq!(view(&r).max(0, |p| p.x[0]), 17.0);
    assert_eq!(view(&r).max(0, |p| -p.x[2]), 18.0);
    let grid: &mut Z4cGrid = &mut r.levels[0][0].grid;
    let at = grid.index(3, 4, 5) + Z_ALPHA;
    grid.raw_mut()[at] = f64::NAN;
    assert!(view(&r).max(0, |p| p.lapse).is_nan() && view(&r).max(1, |p| p.lapse).is_finite());
}

/// A star in its cells: the density averaged to the points, and the rest mass from it near that of the cells.
#[test]
fn a_fluid_is_seen_at_the_points() {
    use crate::hydro::fluid3d::Tov;
    use crate::hydro::fluid_options::FluidOptions;
    use crate::hydro::fluid_tree::FluidTree;
    let tov = Tov::solve(100.0, 2.0, 1.28e-3);
    let boundary = Z4cBoundary::Sommerfeld;
    let mut r = RefinedTree::new(vec![vec![(Z4cGrid::new(33, 1.5, boundary), [0.0; 3])], vec![(Z4cGrid::new(33, 0.75, boundary), [0.0; 3])]]).unwrap();
    r.fill_from_adm(|x| tov.at(x).0);
    let eos = crate::hydro::eos::GammaLaw { gamma: 2.0 };
    let t = FluidTree::new(r, FluidOptions::new(eos, 1e-10), |x| tov.at(x).1, Default::default(), 0.1, false).unwrap();
    let v = View::new(Sampler::of_stars(&t, [0.0; 3]), &[], 0.1);
    let (mass, cells) = (v.total(|p| p.density * p.sqrt_det()), t.rest_mass());
    println!("rest mass from the points {mass}, from the cells {cells}");
    assert!((mass / cells - 1.0).abs() < 1e-2);
    let centre = v.sample([0.0; 3], |p| p.density).unwrap();
    assert!((centre / 1.28e-3 - 1.0).abs() < 0.03, "{centre}");
}

/// Many threads ask for the fluid of one box at the same time, each time of a new view. The fluid is found by parallel work, and a thread that
/// waits for that work may take up another of the places; no thread may then wait for itself.
#[test]
fn threads_that_ask_for_the_fluid_at_once_do_not_wait_for_themselves() {
    use crate::hydro::fluid3d::Tov;
    use crate::hydro::fluid_options::FluidOptions;
    use crate::hydro::fluid_tree::FluidTree;
    let (done, ended) = std::sync::mpsc::channel();
    std::thread::spawn(move || {
        let tov = Tov::solve(100.0, 2.0, 1.28e-3);
        let mut r = RefinedTree::new(vec![vec![(Z4cGrid::new(33, 1.5, Z4cBoundary::Sommerfeld), [0.0; 3])]]).unwrap();
        r.fill_from_adm(|x| tov.at(x).0);
        let eos = crate::hydro::eos::GammaLaw { gamma: 2.0 };
        let t = FluidTree::new(r, FluidOptions::new(eos, 1e-10), |x| tov.at(x).1, Default::default(), 0.1, false).unwrap();
        let pool = rayon::ThreadPoolBuilder::new().num_threads(8).build().unwrap();
        let bits: Vec<u64> = (0..200)
            .map(|i| {
                let v = View::new(Sampler::of_stars(&t, [0.0; 3]), &[], 0.1);
                pool.install(|| {
                    if i % 2 == 0 {
                        v.sphere(5.0, 16, |p| p.density).unwrap().1.iter().sum::<f64>().to_bits()
                    } else {
                        // as an extension may do it itself
                        let q = SphereQuadrature::new(5.0, 16);
                        let s: Vec<f64> = q.nodes.par_iter().map(|q| v.sample(q.x, |p| p.density).unwrap()).collect();
                        s.iter().sum::<f64>().to_bits()
                    }
                })
            })
            .collect();
        done.send(bits).unwrap();
    });
    let bits = ended.recv_timeout(std::time::Duration::from_secs(300)).expect("the threads wait for each other");
    assert!(bits.iter().all(|b| *b == bits[0]));
}
