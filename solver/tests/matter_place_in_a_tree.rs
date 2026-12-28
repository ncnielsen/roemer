//! The place that a matter model of a user's own is given (`MatterPoint::x`): that of the run's coordinates, in every box, in the
//! rates and in the constraints, also after a box has moved, boxes have merged, or a layout has been put back.
use numerical_relativity::mesh::refinement::Refined;
use numerical_relativity::mesh::refinement_tree::RefinedTree;
use numerical_relativity::spacetime::matter::{Matter, MatterDerivs, MatterPoint, StressEnergy};
use numerical_relativity::spacetime::z4c::{Gauge, Z4cParams};
use numerical_relativity::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
use std::sync::{Arc, Mutex};

const N: usize = 25;
const H: f64 = 0.5;
const DT: f64 = 0.125;
type Places = Arc<Mutex<Vec<[f64; 3]>>>;

/// Three fields that grow at the rate x, y, z; without weight. Notes the places at which its stress-energy is asked for.
struct Place(Places);
impl Matter for Place {
    fn name(&self) -> &str {
        "place"
    }
    fn field_names(&self) -> &[&'static str] {
        &["x", "y", "z"]
    }
    fn stress_energy(&self, p: &MatterPoint) -> StressEnergy {
        self.0.lock().unwrap().push(p.x);
        StressEnergy::default()
    }
    fn rhs(&self, p: &MatterPoint, _: &MatterDerivs, out: &mut [f64]) {
        out.copy_from_slice(&p.x);
    }
}

fn grid(h: f64, asked: &Places) -> Z4cGrid {
    let mut g = Z4cGrid::new_with_matter(N, h, Z4cBoundary::Sommerfeld, Arc::new(Place(asked.clone())));
    g.fill_from_adm(|_| ([1.0, 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], 1.0, [0.0; 3]));
    g
}

/// Whether the constraints of the box centred on `origin` ask at the places of the run.
fn constraints(what: &str, g: &Z4cGrid, origin: [f64; 3], asked: &Places) {
    asked.lock().unwrap().clear();
    g.constraints(1.1 * g.h());
    let mut at = asked.lock().unwrap().clone();
    let mut expected: Vec<[f64; 3]> = vec![origin];
    expected.extend((0..6).map(|k| std::array::from_fn(|a| origin[a] + if k / 2 == a { g.h() * (2 * (k % 2)) as f64 - g.h() } else { 0.0 })));
    let order = |a: &[f64; 3], b: &[f64; 3]| a.partial_cmp(b).unwrap();
    at.sort_by(order);
    expected.sort_by(order);
    assert!(at == expected, "{what}: the constraints of the box at {origin:?} ask at {at:?}, not at {expected:?}");
}

/// Whether the rates of the box centred on `origin` are its places, inside the band.
fn rates(what: &str, g: &Z4cGrid, origin: [f64; 3]) {
    let r = g.rhs(&Z4cParams::default().with_gauge(Gauge::frozen()), 0.0);
    let (n, st) = (g.n(), r.len() / g.n().pow(3));
    for i in [3, n / 2, n / 2 + 1, n - 4] {
        let at = g.index(i, n / 2 + 1, i);
        let x = g.point(i, n / 2 + 1, i);
        let place: Vec<f64> = (0..3).map(|a| x[a] + origin[a]).collect();
        assert!(r[at + st - 3..at + st] == place[..], "{what}: the box at {origin:?} gives its point {place:?} as {:?}", &r[at + st - 3..at + st]);
    }
}

fn check(what: &str, r: &RefinedTree, asked: &Places) {
    for node in r.levels.iter().flatten() {
        rates(what, &node.grid, node.origin);
        constraints(what, &node.grid, node.origin, asked);
    }
}

#[test]
fn on_a_tree_with_a_moved_box_merged_boxes_and_a_layout_put_back() {
    let asked = Places::default();
    let tree = |inner: &[[f64; 3]]| RefinedTree::new(vec![vec![(grid(H, &asked), [0.0; 3])], inner.iter().map(|o| (grid(H / 2.0, &asked), *o)).collect()]).unwrap();
    let p = Z4cParams::default().with_gauge(Gauge::frozen());
    let mut r = tree(&[[0.5, 0.0, -0.5]]);
    check("new", &r, &asked);
    // a whole step, with its transfers between the boxes
    r.step(DT, &p, 0.0);
    for node in r.levels.iter().flatten() {
        let g = &node.grid;
        let st = g.raw().len() / N.pow(3);
        let (at, x) = (g.index(6, N / 2, N / 2), g.point(6, N / 2, N / 2));
        for a in 0..3 {
            assert!((g.raw()[at + st - 3 + a] - DT * (x[a] + node.origin[a])).abs() < 1e-14, "after a step: the box at {:?}", node.origin);
        }
    }
    assert!(r.follow(1, &[[-1.0, 0.5, 0.0]]).unwrap());
    assert_eq!(r.levels[1][0].origin, [-1.0, 0.5, 0.0]);
    check("moved", &r, &asked);
    // as a checkpoint is read: the run file's boxes first, then the places of the checkpoint
    let mut again = tree(&[[0.5, 0.0, -0.5]]);
    again.set_layout(&[vec![(N, [0.0; 3], 0)], vec![(N, [-1.0, 0.5, 0.0], 0)]]).unwrap();
    assert_eq!(again.levels[1][0].origin, [-1.0, 0.5, 0.0]);
    check("put back", &again, &asked);
    let merged = {
        let asked = &asked;
        let one = Z4cGrid::new_with_matter(41, H, Z4cBoundary::Sommerfeld, Arc::new(Place(asked.clone())));
        let mut r = RefinedTree::new(vec![vec![(one, [0.0; 3])], vec![(grid(H / 2.0, asked), [-1.0, 0.0, 0.0]), (grid(H / 2.0, asked), [2.0, 0.0, 0.0])]]).unwrap();
        r.fill_from_adm(|_| ([1.0, 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], 1.0, [0.0; 3]));
        r
    };
    assert_eq!(merged.levels[1].len(), 1);
    assert_ne!(merged.levels[1][0].origin, [0.0; 3]);
    check("merged", &merged, &asked);
}

#[test]
fn on_nested_boxes_about_a_centre() {
    let asked = Places::default();
    let mut r = Refined::new_centred(vec![grid(H, &asked), grid(H / 2.0, &asked)], [10.0, 0.0, -2.0]);
    let check = |what: &str, r: &Refined| {
        for l in 0..2 {
            rates(what, &r.levels[l], r.origin(l));
            constraints(what, &r.levels[l], r.origin(l), &asked);
        }
    };
    check("nested", &r);
    r.shift_level(1, [1, 0, -1]);
    assert_eq!(r.origin(1), [10.5, 0.0, -2.5]);
    check("nested, moved", &r);
    let (t, origins, older) = r.checkpoint_state();
    let mut again = Refined::new(vec![grid(H, &asked), grid(H / 2.0, &asked)]);
    again.restore_state(t, origins, older);
    check("nested, put back", &again);
}
