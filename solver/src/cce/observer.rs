//! The `cce_worldtube` observer: the 3+1 metric and its radial derivatives on a coordinate sphere, as spherical-harmonic
//! coefficients, for Cauchy-characteristic extraction afterwards (`roemer cce`).
//!
//! On refinement boxes of vacuum spacetime or of stars: the sphere (radius `radius`, centred on `centre` or the grid's
//! centre) is sampled at the points of a Gauss–Legendre grid (`n_theta` rings, by default 48 or more, so that short
//! waves in the fields are not taken for the modes up to `l_max`) on the finest level one of whose boxes holds the
//! whole sphere with the margin of the stencils. At each point γ_ij = γ̃_ij/χ, α, β^i and their Cartesian gradients
//! (4th-order differences, as the Ψ₄ observers use) are interpolated by 4×4×4 Lagrange interpolation; the radial
//! derivative is n^k ∂_k. The coefficients are written as one row of the series ([`super::worldtube::columns`]); the
//! radius goes into the output's attribute `<series>.radius`.

use super::swsh::Grid;
use super::worldtube::{columns, pack};
use crate::analysis::waveforms::default_worldtube_rings;
use crate::mesh::refinement_tree::RefinedTree;
use crate::run::registry::keys::Keys;
use crate::run::registry::{BuiltObserver, KeySpec, KeyType, ObserverArgs, ObserverEntry, Registry, SystemKind};
use crate::run::{ObserveCx, Observer, SystemView};

const KEYS: &[KeySpec] = &[
    KeySpec::new("radius", KeyType::Number).doc("the worldtube's radius").required().above(0.0).unit("L"),
    KeySpec::new("l_max", KeyType::Integer).doc("angular resolution of the record").or_whole(16).from(4.0).to(48.0),
    KeySpec::new("n_theta", KeyType::Integer).doc("rings of the sphere the record is read from, 2 n_theta points on each; at least l_max + 1").or_computed("48, or 2 (l_max + 1) if that is more").to(512.0),
    KeySpec::new("centre", KeyType::Vec3).doc("the sphere's centre").or_computed("[grid] centre").unit("L"),
];

/// Register the observer (in the built-in registry).
pub fn register(r: &mut Registry) -> Result<(), String> {
    Ok(r.observer(ObserverEntry {
        kind: "cce_worldtube",
        keys: KEYS,
        systems: &[SystemKind::VacuumTree, SystemKind::FluidTree],
        requires: &[],
        doc: "the metric on a worldtube for Cauchy-characteristic extraction (roemer cce)",
        build: Some(build),
    })?)
}

struct CceWorldtube {
    radius: f64,
    centre: Option<[f64; 3]>,
    l_max: usize,
    n_theta: Option<usize>,
    /// The sphere's points, from the first observation on.
    grid: Option<Grid>,
}

fn build(a: &ObserverArgs) -> crate::Result<BuiltObserver> {
    let table = a.spec.keys.clone().into_iter().collect();
    let k = Keys::read(&table, "", KEYS)?;
    let (radius, l_max, n_theta) = (k.num("radius"), k.int("l_max"), k.opt_int("n_theta"));
    if let Some(n) = n_theta.filter(|n| *n < l_max + 1) {
        return Err(format!("n_theta = {n}: {} … 512 (at least l_max + 1)", l_max + 1).into());
    }
    Ok(BuiltObserver { columns: columns(l_max), observer: Box::new(CceWorldtube { radius, centre: k.opt_vec3("centre"), l_max, n_theta, grid: None }) })
}

impl Observer for CceWorldtube {
    fn observe(&mut self, cx: &mut ObserveCx) -> crate::Result<Option<Vec<f64>>> {
        let (tree, centre) = match cx.view {
            SystemView::Tree(v) => (&v.r, self.centre.unwrap_or(v.grid_centre)),
            SystemView::FluidTree(f) => (&f.ft.tree, self.centre.unwrap_or(f.centre)),
            _ => return Err("cce_worldtube observes refinement boxes".into()),
        };
        if self.grid.is_none() {
            cx.out.set_attr(&format!("{}.radius", cx.series), &format!("{}", self.radius));
            let rings = self.n_theta.unwrap_or_else(|| default_worldtube_rings(self.l_max));
            crate::run::wave_marks::keep(cx, rings);
            self.grid = Some(Grid::with_rings(self.l_max, rings));
        }
        let grid = self.grid.as_ref().expect("made above");
        let nodal = sample_tree(tree, centre, self.radius, grid)?;
        let mut row = vec![cx.t];
        row.extend(pack(grid, &nodal));
        Ok(Some(row))
    }
}

/// The twenty functions of a worldtube record ([`super::worldtube::FUNCTIONS`]) at the points of `grid` on the sphere
/// of `radius` about `centre`.
pub fn sample_tree(tree: &RefinedTree, centre: [f64; 3], radius: f64, grid: &Grid) -> Result<[Vec<f64>; 20], String> {
    let pts: Vec<[f64; 3]> = grid.unit_vectors().iter().map(|n| [centre[0] + radius * n[0], centre[1] + radius * n[1], centre[2] + radius * n[2]]).collect();
    // the finest box that holds every point with the margin of the stencils (interpolation ±2, differences ±2)
    let fits = |g: &crate::spacetime::z4c_grid::Z4cGrid, origin: [f64; 3]| {
        let (n, h) = (g.n(), g.h());
        g.dims() == [n, n, n]
            && pts.iter().all(|x| {
                (0..3).all(|a| {
                    let s = (x[a] - origin[a]) / h + 0.5 * (n as f64 - 1.0);
                    s.floor() >= 3.0 && s.floor() + 4.0 <= (n - 1) as f64
                })
            })
    };
    let node = tree
        .levels
        .iter()
        .rev()
        .flat_map(|lv| lv.iter())
        .find(|nd| fits(&nd.grid, nd.origin))
        .ok_or_else(|| format!("no box holds the worldtube of radius {radius} about {centre:?} with the stencils' margin"))?;
    Ok(sample_grid(&node.grid, node.origin, centre, radius, grid))
}

/// [`sample_tree`] on one box (centred at `origin`).
pub fn sample_grid(g: &crate::spacetime::z4c_grid::Z4cGrid, origin: [f64; 3], centre: [f64; 3], radius: f64, grid: &Grid) -> [Vec<f64>; 20] {
    use rayon::prelude::*;
    let (n, h) = (g.n(), g.h());
    let units = grid.unit_vectors();
    let rows: Vec<[f64; 20]> = units
        .par_iter()
        .map(|nv| {
            let x: [f64; 3] = std::array::from_fn(|a| centre[a] + radius * nv[a] - origin[a]);
            let st: Vec<(usize, [f64; 4])> = (0..3).map(|a| crate::analysis::sphere::axis_stencil(x[a], n, h).expect("checked")).collect();
            let mut acc = [0.0; 20];
            for i in 0..4 {
                for j in 0..4 {
                    for k in 0..4 {
                        let w = st[0].1[i] * st[1].1[j] * st[2].1[k];
                        let (ix, iy, iz) = (st[0].0 + i, st[1].0 + j, st[2].0 + k);
                        let (gam, _, dgam) = g.adm_with_derivatives(ix, iy, iz);
                        let (alpha, dalpha, beta, dbeta) = g.gauge_with_derivatives(ix, iy, iz);
                        for c in 0..6 {
                            acc[c] += w * gam[c];
                            acc[6 + c] += w * (0..3).map(|a| nv[a] * dgam[a][c]).sum::<f64>();
                        }
                        for b in 0..3 {
                            acc[12 + b] += w * beta[b];
                            acc[15 + b] += w * (0..3).map(|a| nv[a] * dbeta[a][b]).sum::<f64>();
                        }
                        acc[18] += w * alpha;
                        acc[19] += w * (0..3).map(|a| nv[a] * dalpha[a]).sum::<f64>();
                    }
                }
            }
            acc
        })
        .collect();
    std::array::from_fn(|f| rows.iter().map(|r| r[f]).collect())
}
