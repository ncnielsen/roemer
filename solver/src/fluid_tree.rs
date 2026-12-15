//! Fluids with mesh refinement (roadmap 5f): the cell-centred fluid of [`crate::fluid_cells`] on every box of a
//! [`RefinedTree`], coupled to the spacetime on that box as on one level, with Berger–Oliger sub-cycling.
//!
//! **Stepping.** Every box takes one step of the coupled system (Z4c on its points, the fluid on its cells) by
//! the TVD Runge–Kutta scheme of order 3 that [`crate::fluid3d::FluidZ4c`] uses on one level; a box of level l + 1
//! takes two steps per step of its parent (Berger & Oliger 1984, J. Comput. Phys. 53, 484). At every stage its
//! boundary band of points is filled from the parent as in [`RefinedTree`] (4th-order Lagrange in space, quadratic
//! in time), and its ghost cells ([`crate::fluid_cells::GHOST`] layers inside its edges, 4 with the higher-order
//! schemes of [`crate::fluid_scheme`]) from the parent's cells: linear in time
//! between the parent's states before and after its step, then the limited linear, conservative prolongation of
//! [`crate::fluid_cells`] in space (time interpolation as in Berger & Colella 1989, J. Comput. Phys. 82, 64,
//! sec. 3). With `[evolution] cowling = true` the spacetime stays as set and only the fluid steps.
//!
//! **Restriction.** After the children's two steps the parent cells their active cells cover take the mean of
//! their eight children (volume averaging: the rest mass of the fine cells handed to the coarse one, Berger &
//! Colella sec. 3; Reisswig et al. 2013, sec. II.D.b, "hydrodynamics quantities are averaged"); the spacetime by
//! injection as in [`RefinedTree`].
//!
//! **Refluxing** (Berger & Colella 1989, sec. 3, "conservative fix-up"; Carpet's refluxing, Reisswig et al. 2013,
//! sec. II.D.c). A coarse cell next to a fine box's active region was updated with the coarse flux through their
//! common face, the fine side with the fluxes of four fine faces over two fine steps; the two differ, so rest
//! mass, momentum and energy would leak at every interface. Both sides keep *flux registers*: the time integral
//! of the face fluxes over a step, i.e. the Runge–Kutta weighted sum Δt (F⁽⁰⁾/6 + F⁽¹⁾/6 + 2F⁽²⁾/3) (the TVD RK3
//! update written as u_{n+1} = u_n + Δt Σ_k b_k L(u⁽ᵏ⁾), b = (1/6, 1/6, 2/3)), summed over the two fine steps. After
//! the restriction the coarse cell outside the fine region is corrected by (Φ_coarse − ¼ Σ Φ_fine)/H with the sign
//! of its side, so that it sees exactly the flux the fine cells saw. Then D, S_i and τ summed over the composite
//! grid (every box's active cells not covered by a finer box) change only by what crosses the outer boundary and
//! by the sources: without gravity (flat space) they are conserved to round-off (test). All sums run in a fixed
//! order (axes, sides, faces in index order, the fine faces of a coarse face (0,0), (0,1), (1,0), (1,1)).
//!
//! **Moving boxes.** After the boxes follow their targets (stars: the centre of rest mass of each, see
//! [`FluidTree::centre_of_mass`]) or merge ([`RefinedTree::follow_to`]), or are rebuilt by adaptive refinement,
//! each box's fluid is rebuilt: a cell that was active in a box of the same level before keeps its values, every
//! other cell is prolonged from its (new) parent. The rest mass is unchanged by this to round-off: the cells
//! leaving a box are already held by the parent (restriction), the cells entering one are the conservative
//! prolongation of the parent cells they cover.
//!
//! **Floors and excision.** Every box applies the atmosphere, floors and hydro-excision of the one-level fluid
//! (`fluid_excision_lapse` inside an apparent horizon, the radius and centre set by the runner); cells filled by
//! prolongation or restriction recover their primitives with the same rules. The atmosphere resets change the rest
//! mass by atmosphere amounts, as on one level.

#![allow(clippy::needless_range_loop)] // index loops over the five conserved variables and the stages

use crate::eos::Eos;
use crate::fluid3d::{Atmosphere, Cons5, Prim5};
use crate::fluid_cells::{prolong, CellFluid, Faces};
use crate::fluid_scheme::FluidScheme;
use crate::refinement::Refined;
use crate::refinement_tree::{FollowTarget, RefinedTree};
use crate::z4c::Z4cParams;

/// The fluid on every box of a refinement tree, with the tree's spacetime.
pub struct FluidTree {
    pub tree: RefinedTree,
    /// One fluid per box, `fluids[l][i]` on `tree.levels[l][i]`.
    pub fluids: Vec<Vec<CellFluid>>,
    pub params: Z4cParams,
    pub eps_ko: f64,
    /// The spacetime stays fixed (Cowling): only the fluid steps.
    pub cowling: bool,
    /// Flux correction at the coarse–fine interfaces (on; off only to show what it does).
    pub reflux: bool,
    /// Per box: the flux integral of its own step (boxes with children).
    own: Vec<Vec<Option<Faces>>>,
    /// Per box of level ≥ 1: the flux integral over its parent's step (its two steps).
    up: Vec<Vec<Option<Faces>>>,
}

/// What a box needs from its parent while it steps.
struct Parent<'a> {
    z_old: &'a [f64],
    z_new: &'a [f64],
    z_older: Option<&'a [f64]>,
    pn: usize,
    ph: f64,
    u_old: &'a [Cons5],
    u_new: &'a [Cons5],
    /// The parent's magnetic state before and after its step (empty without a field).
    m_old: &'a [f64],
    m_new: &'a [f64],
    pnc: usize,
    /// The parent cell index of the child's cell 0, per axis.
    off: [usize; 3],
    /// This step covers parent times s0 .. s0 + ds (fractions of the parent step).
    s0: f64,
    ds: f64,
}

/// The parent cell index of box `c`'s cell 0 (per axis), `c` lying in `p` with edges on `p`'s points.
pub fn cell_offset(p: &CellFluid, c: &CellFluid) -> [usize; 3] {
    std::array::from_fn(|a| {
        let lo_c = c.origin[a] - 0.5 * c.nc as f64 * c.h;
        let lo_p = p.origin[a] - 0.5 * p.nc as f64 * p.h;
        ((lo_c - lo_p) / p.h).round() as usize
    })
}

/// Whether entry `c` of the vertex lattice holds component `k` of the magnetic state (0–2: A_k, 3: Φ̃) in a box of
/// `nc` cells per side, and whether it is active (updated by the box: [`crate::mhd::block`]) with `g` ghost layers.
fn mag_entry(nc: usize, g: usize, c: [usize; 3], k: usize) -> (bool, bool) {
    let exists = (0..3).all(|a| if a == k { c[a] < nc } else { c[a] <= nc });
    let active = (0..3).all(|a| if a == k { (g..nc - g).contains(&c[a]) } else { (g..=nc - g).contains(&c[a]) });
    (exists, active)
}

/// The value of component `k` of the magnetic state at entry `c` of a child box from its parent's (`pm` the
/// parent's component by vertex-lattice index, `pn` its vertices per side, `off` the parent vertex of the child's
/// vertex 0). Along an axis where the entry sits on vertices: the parent's value where a child vertex is a parent
/// vertex, the mean of the two neighbours where it lies between them; along A_k's own axis (cell centres): linear
/// with the central slope, A(pc) ± ⅛ (A(pc + 1) − A(pc − 1)) (second order; the two child edges along a parent edge
/// average to it, so the line integral of A along a parent edge, and with it the flux of B̃ through every parent
/// face the child's faces tile, is kept). Any interpolation of A keeps ∇·B̃ = 0 on the child (Etienne et al. 2015,
/// sec. 3.2); IllinoisGRMHD uses Carpet's third-order Lagrange prolongation of A_i and Φ̃ (their sec. 3, step iii).
fn prolong_mag(pm: &[f64], pn: usize, off: [usize; 3], c: [usize; 3], k: usize) -> f64 {
    let mut w: [[(usize, f64); 3]; 3] = [[(0, 0.0); 3]; 3];
    let mut len = [0usize; 3];
    for a in 0..3 {
        let base = off[a] + c[a] / 2;
        if a == k {
            let sgn = if c[a] % 2 == 1 { 0.125 } else { -0.125 };
            w[a] = [(base, 1.0), (base + 1, sgn), (base - 1, -sgn)];
            len[a] = 3;
        } else if c[a].is_multiple_of(2) {
            w[a][0] = (base, 1.0);
            len[a] = 1;
        } else {
            w[a][0] = (base, 0.5);
            w[a][1] = (base + 1, 0.5);
            len[a] = 2;
        }
    }
    let mut s = 0.0;
    for x in 0..len[0] {
        for y in 0..len[1] {
            for z in 0..len[2] {
                let (i, wi) = w[0][x];
                let (j, wj) = w[1][y];
                let (l, wl) = w[2][z];
                s += wi * wj * wl * pm[(i * pn + j) * pn + l];
            }
        }
    }
    s
}

fn zero_faces(n: usize) -> Faces {
    std::array::from_fn(|_| vec![[0.0; 5]; n])
}

/// acc += c F (every face).
fn accumulate(acc: &mut Option<Faces>, f: &Faces, c: f64) {
    if let Some(acc) = acc {
        for a in 0..3 {
            for (x, y) in acc[a].iter_mut().zip(&f[a]) {
                for v in 0..5 {
                    x[v] += c * y[v];
                }
            }
        }
    }
}

impl FluidTree {
    /// The fluid on every box of `tree` (whose spacetime is set), primitives from `prim` (global coordinates) at
    /// the cells' centres; the coarse cells under finer boxes then take their children's mean, so that the levels
    /// agree from the start.
    pub fn new(tree: RefinedTree, eos: impl Into<Eos>, rho_atm: f64, prim: impl Fn([f64; 3]) -> Prim5 + Sync, params: Z4cParams, eps_ko: f64, cowling: bool) -> Result<Self, String> {
        Self::with_scheme(tree, eos, rho_atm, prim, params, eps_ko, cowling, FluidScheme::default())
    }

    /// As [`FluidTree::new`], every box's fluid with the numerical scheme `scheme` (and its ghost layers).
    #[allow(clippy::too_many_arguments)]
    pub fn with_scheme(tree: RefinedTree, eos: impl Into<Eos>, rho_atm: f64, prim: impl Fn([f64; 3]) -> Prim5 + Sync, params: Z4cParams, eps_ko: f64, cowling: bool, scheme: FluidScheme) -> Result<Self, String> {
        Self::with_atmosphere(tree, eos, rho_atm, Atmosphere::default(), prim, params, eps_ko, cowling, scheme)
    }

    /// As [`FluidTree::with_scheme`], every box's fluid with the atmosphere's treatment `atm`
    /// ([`crate::fluid3d::Atmosphere`]).
    #[allow(clippy::too_many_arguments)]
    pub fn with_atmosphere(tree: RefinedTree, eos: impl Into<Eos>, rho_atm: f64, atm: Atmosphere, prim: impl Fn([f64; 3]) -> Prim5 + Sync, params: Z4cParams, eps_ko: f64, cowling: bool, scheme: FluidScheme) -> Result<Self, String> {
        let eos = eos.into();
        let g = scheme.ghost();
        for (l, lv) in tree.levels.iter().enumerate() {
            for nd in lv {
                let nc = nd.grid.n() - 1;
                if l > 0 && nc <= 2 * g {
                    return Err(format!("a level-{l} box of {} points is too small for the {} ghost cells of the {} reconstruction", nd.grid.n(), g, scheme.reconstruction.name()));
                }
            }
        }
        let fluids: Vec<Vec<CellFluid>> = tree.levels.iter().map(|lv| lv.iter().map(|nd| CellFluid::with_atmosphere(eos, &nd.grid, nd.origin, rho_atm, atm, &prim, scheme)).collect()).collect();
        let mut ft = Self { tree, fluids, params, eps_ko, cowling, reflux: true, own: Vec::new(), up: Vec::new() };
        ft.reset_registers();
        for l in (1..ft.fluids.len()).rev() {
            for c in 0..ft.fluids[l].len() {
                ft.restrict(l, c)?;
            }
            for i in 0..ft.fluids[l - 1].len() {
                ft.fluids[l - 1][i].update_primitives()?;
            }
        }
        Ok(ft)
    }

    fn reset_registers(&mut self) {
        self.own = self.fluids.iter().map(|l| vec![None; l.len()]).collect();
        self.up = self.fluids.iter().map(|l| vec![None; l.len()]).collect();
    }

    /// Set the hydro-excision of every box (as [`crate::fluid3d::Fluid3d`]'s, about the global `centre`).
    pub fn set_excision(&mut self, lapse: f64, radius: f64, centre: [f64; 3]) {
        for f in self.fluids.iter_mut().flatten() {
            f.excision_lapse = lapse;
            f.excision_radius = radius;
            f.excision_centre = centre;
        }
    }

    /// Whether the excision has acted on any box.
    pub fn excised(&self) -> bool {
        self.fluids.iter().flatten().any(|f| f.excised)
    }

    fn children(&self, l: usize, i: usize) -> Vec<usize> {
        match self.tree.levels.get(l + 1) {
            Some(next) => (0..next.len()).filter(|&c| next[c].parent == i).collect(),
            None => Vec::new(),
        }
    }

    /// The parent cells box (l, c)'s active cells cover, per axis: `base + 1 .. base + 1 + m`, returned as (base, m):
    /// base = off + g/2 − 1 with `off` the parent cell of the box's cell 0 and g its ghost layers (g/2 parent cells).
    fn covered(&self, l: usize, c: usize) -> ([usize; 3], usize) {
        let (p, ch) = (&self.fluids[l - 1][self.tree.levels[l][c].parent], &self.fluids[l][c]);
        let g = ch.ghost();
        (cell_offset(p, ch).map(|o| o + g / 2 - 1), (ch.nc - 2 * g) / 2)
    }

    /// One step of the coarsest level by `dt` (level l takes 2^l steps).
    pub fn step(&mut self, dt: f64) -> Result<(), String> {
        if self.own.len() != self.fluids.len() || self.own.iter().zip(&self.fluids).any(|(a, b)| a.len() != b.len()) {
            self.reset_registers();
        }
        self.advance(0, 0, dt, None)?;
        self.tree.t += dt;
        Ok(())
    }

    /// The stage rates of box (l, i): the fluid's on its cells (with its face fluxes) and, unless Cowling, Z4c's
    /// with the fluid's stress-energy as the source (as [`crate::fluid3d::FluidZ4c`]).
    #[allow(clippy::type_complexity)] // (Z4c's rates, the fluid's, the magnetic state's, the face fluxes)
    fn rates(&mut self, l: usize, i: usize) -> Result<(Vec<f64>, Vec<Cons5>, Vec<f64>, Faces), String> {
        let grid = &mut self.tree.levels[l][i].grid;
        let fluid = &mut self.fluids[l][i];
        if !self.cowling {
            fluid.refresh_metric(grid);
        }
        let u = fluid.u.clone();
        let (kf, km, faces) = if fluid.mhd.is_some() {
            let m = fluid.mag.clone();
            fluid.rhs_mhd(&u, &m)?
        } else {
            let (kf, faces) = fluid.rhs(&u)?;
            (kf, Vec::new(), faces)
        };
        let kz = if self.cowling {
            Vec::new()
        } else {
            grid.set_source(Some(std::sync::Arc::new(fluid.stress_energy_points())));
            grid.rhs(&self.params, self.eps_ko)
        };
        Ok((kz, kf, km, faces))
    }

    /// Fill box (l, i)'s ghost cells from the parent at parent-step fraction `s`.
    fn fill_ghosts(fluid: &mut CellFluid, p: &Parent, s: f64) -> Result<(), String> {
        let (w_old, w_new) = (1.0 - s, s);
        let pu = |q: usize| -> Cons5 { std::array::from_fn(|v| w_old * p.u_old[q][v] + w_new * p.u_new[q][v]) };
        let nc = fluid.nc;
        for i in 0..nc {
            for j in 0..nc {
                for k in 0..nc {
                    if fluid.active(i) && fluid.active(j) && fluid.active(k) {
                        continue;
                    }
                    let c = [i, j, k];
                    let pc: [usize; 3] = std::array::from_fn(|a| p.off[a] + c[a] / 2);
                    let side: [usize; 3] = std::array::from_fn(|a| c[a] % 2);
                    let idx = fluid.idx(i, j, k);
                    fluid.u[idx] = prolong(&pu, p.pnc, pc, side);
                }
            }
        }
        if fluid.mhd.is_some() {
            let (n, pn) = (nc + 1, p.pnc + 1);
            let (nv, pnv) = (n * n * n, pn * pn * pn);
            let g = fluid.ghost();
            let pm: Vec<f64> = p.m_old.iter().zip(p.m_new).map(|(a, b)| w_old * a + w_new * b).collect();
            for k in 0..4 {
                for q in 0..nv {
                    let c = [q / (n * n), (q / n) % n, q % n];
                    let (exists, active) = mag_entry(nc, g, c, k);
                    if exists && !active {
                        fluid.mag[k * nv + q] = prolong_mag(&pm[k * pnv..(k + 1) * pnv], pn, p.off, c, k);
                    }
                }
            }
        }
        Ok(())
    }

    /// One TVD RK3 step of box (l, i), band and ghosts filled from the parent at every stage, the face fluxes
    /// integrated into its registers.
    fn rk3_box(&mut self, l: usize, i: usize, dt: f64, parent: Option<&Parent>) -> Result<(), String> {
        let offset: [f64; 3] = if l > 0 {
            let p = &self.tree.levels[l - 1][self.tree.levels[l][i].parent];
            std::array::from_fn(|a| self.tree.levels[l][i].origin[a] - p.origin[a])
        } else {
            [0.0; 3]
        };
        let cowling = self.cowling;
        let fill = |ft: &mut Self, frac: f64| -> Result<(), String> {
            if let Some(p) = parent {
                let s = p.s0 + frac * p.ds;
                if !cowling {
                    Refined::fill_band(&mut ft.tree.levels[l][i].grid, p.pn, p.ph, offset, p.z_old, p.z_new, p.z_older, s);
                }
                Self::fill_ghosts(&mut ft.fluids[l][i], p, s)?;
            }
            Ok(())
        };
        // the ghosts at the start of the step (the parent may have been corrected since the last fill)
        if let Some(p) = parent {
            Self::fill_ghosts(&mut self.fluids[l][i], p, p.s0)?;
        }
        let comb = |a: f64, x: &[f64], b: f64, y: &[f64], c: f64, k: &[f64], out: &mut [f64]| {
            for i in 0..out.len() {
                out[i] = a * x[i] + b * y[i] + c * k[i];
            }
        };
        let combf = |a: f64, x: &[Cons5], b: f64, y: &[Cons5], c: f64, k: &[Cons5]| -> Vec<Cons5> {
            x.iter().zip(y).zip(k).map(|((x, y), k)| std::array::from_fn(|v| a * x[v] + b * y[v] + c * k[v])).collect()
        };
        let z0 = if cowling { Vec::new() } else { self.tree.levels[l][i].grid.raw().to_vec() };
        self.fluids[l][i].stage_dt = dt;
        let u0 = self.fluids[l][i].u.clone();
        let m0 = self.fluids[l][i].mag.clone();
        let combm = |a: f64, x: &[f64], b: f64, y: &[f64], c: f64, k: &[f64]| -> Vec<f64> { x.iter().zip(y).zip(k).map(|((x, y), k)| a * x + b * y + c * k).collect() };
        let mut m1 = Vec::new();
        let weights = [dt / 6.0, dt / 6.0, 2.0 / 3.0 * dt];
        let (mut z1, mut u1) = (Vec::new(), Vec::new());
        let (mut z2, mut u2) = (Vec::new(), Vec::new());
        let mut m2 = Vec::new();
        for stage in 0..3 {
            let (kz, kf, km, faces) = self.rates(l, i)?;
            accumulate(&mut self.own[l][i], &faces, weights[stage]);
            accumulate(&mut self.up[l][i], &faces, weights[stage]);
            let g = &mut self.tree.levels[l][i].grid;
            let f = &mut self.fluids[l][i];
            match stage {
                0 => {
                    if !cowling {
                        comb(1.0, &z0, 0.0, &z0, dt, &kz, g.raw_mut());
                    }
                    f.u = combf(1.0, &u0, 0.0, &u0, dt, &kf);
                    if f.mhd.is_some() {
                        f.mag = combm(1.0, &m0, 0.0, &m0, dt, &km);
                    }
                    fill(self, 1.0)?;
                    u1 = self.fluids[l][i].u.clone();
                    m1 = self.fluids[l][i].mag.clone();
                    if !cowling {
                        z1 = self.tree.levels[l][i].grid.raw().to_vec();
                    }
                }
                1 => {
                    if !cowling {
                        comb(0.75, &z0, 0.25, &z1, 0.25 * dt, &kz, g.raw_mut());
                    }
                    f.u = combf(0.75, &u0, 0.25, &u1, 0.25 * dt, &kf);
                    if f.mhd.is_some() {
                        f.mag = combm(0.75, &m0, 0.25, &m1, 0.25 * dt, &km);
                    }
                    fill(self, 0.5)?;
                    u2 = self.fluids[l][i].u.clone();
                    m2 = self.fluids[l][i].mag.clone();
                    if !cowling {
                        z2 = self.tree.levels[l][i].grid.raw().to_vec();
                    }
                }
                _ => {
                    if !cowling {
                        comb(1.0 / 3.0, &z0, 2.0 / 3.0, &z2, 2.0 / 3.0 * dt, &kz, g.raw_mut());
                    }
                    f.u = combf(1.0 / 3.0, &u0, 2.0 / 3.0, &u2, 2.0 / 3.0 * dt, &kf);
                    if f.mhd.is_some() {
                        f.mag = combm(1.0 / 3.0, &m0, 2.0 / 3.0, &m2, 2.0 / 3.0 * dt, &km);
                    }
                    fill(self, 1.0)?;
                }
            }
        }
        if !cowling {
            let (g, f) = (&self.tree.levels[l][i].grid, &mut self.fluids[l][i]);
            f.refresh_metric(g);
        }
        self.fluids[l][i].update_primitives()
    }

    /// Advance box (l, i) and its subtree by `dt`.
    fn advance(&mut self, l: usize, i: usize, dt: f64, parent: Option<&Parent>) -> Result<(), String> {
        let kids = self.children(l, i);
        let nc3 = self.fluids[l][i].u.len();
        self.own[l][i] = (self.reflux && !kids.is_empty()).then(|| zero_faces(nc3));
        let z_old = if self.cowling { Vec::new() } else { self.tree.levels[l][i].grid.raw().to_vec() };
        let u_old = self.fluids[l][i].u.clone();
        let m_old = self.fluids[l][i].mag.clone();
        self.rk3_box(l, i, dt, parent)?;
        if kids.is_empty() {
            return Ok(());
        }
        let z_new = if self.cowling { Vec::new() } else { self.tree.levels[l][i].grid.raw().to_vec() };
        let u_new = self.fluids[l][i].u.clone();
        let m_new = self.fluids[l][i].mag.clone();
        let (pn, ph, pnc) = (self.tree.levels[l][i].grid.n(), self.tree.levels[l][i].grid.h(), self.fluids[l][i].nc);
        for &c in &kids {
            let off = cell_offset(&self.fluids[l][i], &self.fluids[l + 1][c]);
            let n3 = self.fluids[l + 1][c].u.len();
            self.up[l + 1][c] = self.reflux.then(|| zero_faces(n3));
            let older = self.tree.older(l + 1, c).map(|v| v.to_vec());
            self.tree.set_older(l + 1, c, None);
            for half in 0..2 {
                let p = Parent { z_old: &z_old, z_new: &z_new, z_older: older.as_deref(), pn, ph, u_old: &u_old, u_new: &u_new, m_old: &m_old, m_new: &m_new, pnc, off, s0: 0.5 * half as f64, ds: 0.5 };
                self.advance(l + 1, c, 0.5 * dt, Some(&p))?;
            }
            if !self.cowling {
                self.tree.set_older(l + 1, c, Some(z_old.clone()));
                let offset: [f64; 3] = std::array::from_fn(|a| self.tree.levels[l + 1][c].origin[a] - self.tree.levels[l][i].origin[a]);
                let (lo, hi) = self.tree.levels.split_at_mut(l + 1);
                Refined::restrict(&mut lo[l][i].grid, &hi[0][c].grid, offset);
            }
            self.restrict(l + 1, c)?;
            if self.reflux {
                self.reflux_into_parent(l + 1, c);
            }
            self.up[l + 1][c] = None;
        }
        self.own[l][i] = None;
        self.fluids[l][i].update_primitives()
    }

    /// The parent cells under box (l, c)'s active cells take the mean of their eight children (conserved variables).
    fn restrict(&mut self, l: usize, c: usize) -> Result<(), String> {
        let (off, m) = self.covered(l, c);
        let p = self.tree.levels[l][c].parent;
        let (lo, hi) = self.fluids.split_at_mut(l);
        let (pf, cf) = (&mut lo[l - 1][p], &hi[0][c]);
        let g = cf.ghost();
        for i in 0..m {
            for j in 0..m {
                for k in 0..m {
                    let mut s = [0.0; 5];
                    for d in 0..8 {
                        let q = cf.idx(g + 2 * i + (d >> 2), g + 2 * j + ((d >> 1) & 1), g + 2 * k + (d & 1));
                        for v in 0..5 {
                            s[v] += cf.u[q][v];
                        }
                    }
                    let pi = pf.idx(off[0] + 1 + i, off[1] + 1 + j, off[2] + 1 + k);
                    pf.u[pi] = std::array::from_fn(|v| 0.125 * s[v]);
                }
            }
        }
        if cf.mhd.is_some() {
            // the magnetic state on the parent's edges and vertices the child's active region covers (its boundary
            // included): Φ̃ by injection (a parent vertex is a child vertex), A_k by the mean of the two child edges
            // along the parent edge (the line integral of A, so that the flux of B̃ through a parent face is the sum
            // over the child faces tiling it, Stokes). The child evolved its boundary edges with its own electric
            // fields, so this restriction is the refluxing of the induction equation: the parent's boundary edges
            // take the time integral of the fine electric fields, as the corrected EMFs of constrained-transport
            // refinement do (Balsara 2001, J. Comput. Phys. 174, 614; for the vector potential Etienne et al. 2012).
            let (n, pn) = (cf.nc + 1, pf.nc + 1);
            let (nv, pnv) = (n * n * n, pn * pn * pn);
            let cv = |c: [usize; 3]| (c[0] * n + c[1]) * n + c[2];
            let pv = |c: [usize; 3]| (c[0] * pn + c[1]) * pn + c[2];
            for i in 0..=m {
                for j in 0..=m {
                    for k in 0..=m {
                        let ci = [g + 2 * i, g + 2 * j, g + 2 * k];
                        let pc = [off[0] + 1 + i, off[1] + 1 + j, off[2] + 1 + k];
                        pf.mag[3 * pnv + pv(pc)] = cf.mag[3 * nv + cv(ci)];
                        for a in 0..3 {
                            if [i, j, k][a] == m {
                                continue;
                            }
                            let mut c2 = ci;
                            c2[a] += 1;
                            pf.mag[a * pnv + pv(pc)] = 0.5 * (cf.mag[a * nv + cv(ci)] + cf.mag[a * nv + cv(c2)]);
                        }
                    }
                }
            }
        }
        Ok(())
    }

    /// Correct the parent cells next to box (l, c)'s active region by the difference of the coarse and the fine
    /// flux integrals through their common faces (Berger & Colella's refluxing).
    fn reflux_into_parent(&mut self, l: usize, c: usize) {
        let (off, m) = self.covered(l, c);
        let p = self.tree.levels[l][c].parent;
        let (Some(fine), Some(coarse)) = (self.up[l][c].take(), self.own[l - 1][p].as_ref()) else { return };
        let cf = &self.fluids[l][c];
        let (nf, pnc, hp, g) = (cf.nc, self.fluids[l - 1][p].nc, self.fluids[l - 1][p].h, cf.ghost());
        let fidx = |c: [usize; 3]| (c[0] * nf + c[1]) * nf + c[2];
        let pidx = |c: [usize; 3]| (c[0] * pnc + c[1]) * pnc + c[2];
        let mut corrections: Vec<(usize, Cons5)> = Vec::new();
        for a in 0..3 {
            let (b, d) = ((a + 1) % 3, (a + 2) % 3);
            for side in 0..2 {
                // the coarse face: the low face of the cell inside (low side) or of the cell outside (high side)
                let (pa_face, pa_out, fa) = if side == 0 { (off[a] + 1, off[a], g) } else { (off[a] + 1 + m, off[a] + 1 + m, nf - g) };
                for i in 0..m {
                    for j in 0..m {
                        let mut pc = [0usize; 3];
                        pc[a] = pa_face;
                        pc[b] = off[b] + 1 + i;
                        pc[d] = off[d] + 1 + j;
                        let phi_c = coarse[a][pidx(pc)];
                        let mut s = [0.0; 5];
                        for e in 0..4 {
                            let mut fc = [0usize; 3];
                            fc[a] = fa;
                            fc[b] = g + 2 * i + (e >> 1);
                            fc[d] = g + 2 * j + (e & 1);
                            let f = fine[a][fidx(fc)];
                            for v in 0..5 {
                                s[v] += f[v];
                            }
                        }
                        let mut out = pc;
                        out[a] = pa_out;
                        let sign = if side == 0 { 1.0 } else { -1.0 };
                        let delta: Cons5 = std::array::from_fn(|v| sign * (phi_c[v] - 0.25 * s[v]) / hp);
                        corrections.push((pidx(out), delta));
                    }
                }
            }
        }
        let pf = &mut self.fluids[l - 1][p];
        for (q, d) in corrections {
            for v in 0..5 {
                pf.u[q][v] += d[v];
            }
        }
    }

    /// Whether cell `q` of box (l, i) lies under a child's active cells.
    fn is_covered(&self, l: usize, i: usize, q: usize) -> bool {
        let nc = self.fluids[l][i].nc;
        let c = [q / (nc * nc), (q / nc) % nc, q % nc];
        self.children(l, i).into_iter().any(|ch| {
            let (off, m) = self.covered(l + 1, ch);
            (0..3).all(|a| c[a] > off[a] && c[a] <= off[a] + m)
        })
    }

    /// Sum of `f(cell values, cell volume, global centre)` over the composite grid: every cell of level 0 (its ghost
    /// layers included, as the one-level fluid's rest mass includes its outer layers) and the active cells of the
    /// finer boxes, without the cells under a finer box. In a fixed order (levels, boxes, cells).
    pub fn composite_sum(&self, f: impl Fn(&CellFluid, usize, f64) -> f64) -> f64 {
        let mut total = 0.0;
        for l in 0..self.fluids.len() {
            for i in 0..self.fluids[l].len() {
                let fl = &self.fluids[l][i];
                let vol = fl.h * fl.h * fl.h;
                let kids = self.children(l, i);
                let cover: Vec<([usize; 3], usize)> = kids.iter().map(|&c| self.covered(l + 1, c)).collect();
                let nc = fl.nc;
                let mut s = 0.0;
                for q in 0..fl.u.len() {
                    let c = [q / (nc * nc), (q / nc) % nc, q % nc];
                    if l > 0 && !(0..3).all(|a| fl.active(c[a])) {
                        continue;
                    }
                    if cover.iter().any(|(off, m)| (0..3).all(|a| c[a] > off[a] && c[a] <= off[a] + m)) {
                        continue;
                    }
                    s += f(fl, q, vol);
                }
                total += s;
            }
        }
        total
    }

    /// Total rest mass ∫ D d³x over the composite grid.
    pub fn rest_mass(&self) -> f64 {
        self.composite_sum(|f, q, vol| f.u[q][0] * vol)
    }

    /// Component `v` (0: D, 1–3: S_i, 4: τ) of the conserved variables integrated over the composite grid.
    pub fn total(&self, v: usize) -> f64 {
        self.composite_sum(|f, q, vol| f.u[q][v] * vol)
    }

    /// The composite rest mass outside the coordinate sphere of radius `r` about `centre`.
    pub fn rest_mass_outside(&self, centre: [f64; 3], r: f64) -> f64 {
        self.composite_sum(|f, q, vol| {
            let x = f.centre_of(q);
            let d: f64 = (0..3).map(|a| (x[a] - centre[a]).powi(2)).sum();
            if d > r * r { f.u[q][0] * vol } else { 0.0 }
        })
    }

    /// The largest rest-mass density on the composite grid.
    pub fn max_density(&self) -> f64 {
        let mut m = 0.0f64;
        for (l, lv) in self.fluids.iter().enumerate() {
            for (i, f) in lv.iter().enumerate() {
                let nc = f.nc;
                for q in 0..f.q.len() {
                    let c = [q / (nc * nc), (q / nc) % nc, q % nc];
                    if (l == 0 || (0..3).all(|a| f.active(c[a]))) && !self.is_covered(l, i, q) {
                        m = m.max(f.q[q][0]);
                    }
                }
            }
        }
        m
    }

    /// The finest box containing the global point `x`: (level, index).
    pub fn finest_at(&self, x: [f64; 3]) -> (usize, usize) {
        self.tree.finest_at(x)
    }

    /// The rest-mass density at the global point `x`: of the cell containing it on the finest box there (at a
    /// point shared by cells, the one above it along every axis).
    pub fn density_at(&self, x: [f64; 3]) -> f64 {
        let (l, i) = self.finest_at(x);
        let f = &self.fluids[l][i];
        f.cell_at(x).map_or(f64::NAN, |q| f.q[q][0])
    }

    /// The lapse at the global point `x` (finest box; the grid point nearest to it).
    pub fn lapse_at(&self, x: [f64; 3]) -> f64 {
        let (l, i) = self.finest_at(x);
        let nd = &self.tree.levels[l][i];
        let (n, h) = (nd.grid.n(), nd.grid.h());
        let ix: Vec<usize> = (0..3).map(|a| (((x[a] - nd.origin[a]) / h + (n - 1) as f64 / 2.0).round().max(0.0) as usize).min(n - 1)).collect();
        nd.grid.get(ix[0], ix[1], ix[2], crate::z4c::Z_ALPHA)
    }

    /// The centre of rest mass (∫ D x d³x / ∫ D d³x) of the matter within `radius` of `near` whose density exceeds
    /// `rho_min`, on the composite grid: where a star is (its boxes follow it). None when no such matter is there.
    pub fn centre_of_mass(&self, near: [f64; 3], radius: f64, rho_min: f64) -> Option<[f64; 3]> {
        let sel = |f: &CellFluid, q: usize| {
            let x = f.centre_of(q);
            let d: f64 = (0..3).map(|a| (x[a] - near[a]).powi(2)).sum();
            d < radius * radius && f.q[q][0] > rho_min
        };
        let m = self.composite_sum(|f, q, vol| if sel(f, q) { f.u[q][0] * vol } else { 0.0 });
        (m > 0.0).then(|| std::array::from_fn(|a| self.composite_sum(|f, q, vol| if sel(f, q) { f.u[q][0] * vol * f.centre_of(q)[a] } else { 0.0 }) / m))
    }

    /// Move the boxes of levels `from`.. toward `target` ([`RefinedTree::follow_to`]: whole parent cells, merged
    /// when they meet) and rebuild the fluids of the boxes that changed. Returns whether anything moved.
    pub fn follow_to(&mut self, from: usize, target: FollowTarget) -> Result<bool, String> {
        if !self.tree.needs_follow_to(from, target) {
            return Ok(false);
        }
        let old = self.snapshot();
        let changed = self.tree.follow_to(from, target)?;
        self.rebuild(old)?;
        Ok(changed)
    }

    /// Turn the magnetic field on in every box (roadmap 0.10, [`crate::mhd`]): the vector potential `pot(x, p)` (x
    /// global, p the pressure at the edge, [`CellFluid::enable_mhd`]) at every box's edges, Φ̃ = 0, the conserved variables recomputed with the field; then, finest
    /// level first, the parents take their children's values where these cover them (as [`FluidTree::new`] does).
    pub fn enable_mhd(&mut self, params: crate::mhd::MhdParams, pot: impl Fn([f64; 3], f64) -> [f64; 3] + Sync) -> Result<(), String> {
        for l in 0..self.fluids.len() {
            for i in 0..self.fluids[l].len() {
                let grid = &self.tree.levels[l][i].grid;
                self.fluids[l][i].enable_mhd(params, grid, &pot);
            }
        }
        for l in (1..self.fluids.len()).rev() {
            for c in 0..self.fluids[l].len() {
                self.restrict(l, c)?;
            }
            for i in 0..self.fluids[l - 1].len() {
                self.fluids[l - 1][i].update_primitives()?;
            }
        }
        Ok(())
    }

    /// Whether the fluid carries a magnetic field.
    pub fn mhd(&self) -> bool {
        self.fluids[0][0].mhd.is_some()
    }

    /// The magnetic diagnostics over the composite grid: (E_mag = ½ ∫ W b² √γ d³x, max |∇·B̃|, its L2 norm
    /// √(Σ (∇·B̃)² h³), max |B| = √(B_i B^i)) — the active cells of every box not covered by a finer one (level 0
    /// without its ghost layers).
    pub fn magnetic_diagnostics(&self) -> (f64, f64, f64, f64) {
        let (mut e, mut dmax, mut d2, mut bmax) = (0.0, 0.0f64, 0.0, 0.0f64);
        for l in 0..self.fluids.len() {
            for i in 0..self.fluids[l].len() {
                let f = &self.fluids[l][i];
                if f.mhd.is_none() {
                    continue;
                }
                let bt = f.face_fields();
                let vol = f.h * f.h * f.h;
                let nc = f.nc;
                let cover: Vec<([usize; 3], usize)> = self.children(l, i).iter().map(|&c| self.covered(l + 1, c)).collect();
                for q in 0..f.u.len() {
                    let c = [q / (nc * nc), (q / nc) % nc, q % nc];
                    if !(0..3).all(|a| f.active(c[a])) || cover.iter().any(|(off, m)| (0..3).all(|a| c[a] > off[a] && c[a] <= off[a] + m)) {
                        continue;
                    }
                    e += f.magnetic_energy_density(q) * vol;
                    let d = f.divergence(&bt, c);
                    dmax = dmax.max(d.abs());
                    d2 += d * d * vol;
                    let b = f.bc[q];
                    let bl = crate::fluid3d::lower(&f.metric_at(q).g, b);
                    bmax = bmax.max((b[0] * bl[0] + b[1] * bl[1] + b[2] * bl[2]).sqrt());
                }
            }
        }
        (e, dmax, d2.sqrt(), bmax)
    }

    /// The fluids' state with their boxes' positions, before the boxes change.
    pub fn snapshot(&self) -> Vec<Vec<CellFluid>> {
        self.fluids.clone()
    }

    /// Rebuild the fluids after the tree's boxes changed (followed, merged or regridded), `old` the fluids before:
    /// coarsest level first, a box unchanged in place keeps its fluid, other cells take the values of a box of the
    /// same level whose active cells held them, else the prolongation of the new parent.
    pub fn rebuild(&mut self, old: Vec<Vec<CellFluid>>) -> Result<(), String> {
        let template = &old[0][0];
        let (eos, rho_atm, atm, scheme) = (template.eos, template.rho_atm, template.atm, template.scheme);
        let (ex_l, ex_r, ex_c) = (template.excision_lapse, template.excision_radius, template.excision_centre);
        let mut fluids: Vec<Vec<CellFluid>> = vec![old[0].clone()];
        for l in 1..self.tree.levels.len() {
            let mut level = Vec::new();
            for i in 0..self.tree.levels[l].len() {
                let nd = &self.tree.levels[l][i];
                if let Some(f) = old.get(l).and_then(|lv| lv.iter().find(|f| f.origin == nd.origin && f.nc + 1 == nd.grid.n())) {
                    let mut f = f.clone();
                    if self.cowling {
                        f.refresh_metric(&nd.grid);
                    }
                    level.push(f);
                    continue;
                }
                let fill = |_: [f64; 3]| [rho_atm, 0.0, 0.0, 0.0, 0.0];
                let mut f = CellFluid::with_atmosphere(eos, &nd.grid, nd.origin, rho_atm, atm, fill, scheme);
                f.excision_lapse = ex_l;
                f.excision_radius = ex_r;
                f.excision_centre = ex_c;
                let pf = &fluids[l - 1][nd.parent];
                let off = cell_offset(pf, &f);
                let pu = |q: usize| pf.u[q];
                let nc = f.nc;
                // the magnetic state first (the recovery of the prolonged cells needs their field): an entry held
                // actively by an old box of this level keeps its value, the others are prolonged from the new parent
                if let Some(params) = template.mhd {
                    f.enable_mhd(params, &nd.grid, |_, _| [0.0; 3]);
                    let (n, pn) = (nc + 1, pf.nc + 1);
                    let (nv, pnv) = (n * n * n, pn * pn * pn);
                    let g = f.ghost();
                    for k in 0..4 {
                        let half: [f64; 3] = std::array::from_fn(|a| if a == k { 1.0 } else { 0.0 });
                        for q in 0..nv {
                            let c = [q / (n * n), (q / n) % n, q % n];
                            if !mag_entry(nc, g, c, k).0 {
                                continue;
                            }
                            let x = f.vertex_at(c, half);
                            let kept = old.get(l).and_then(|lv| {
                                lv.iter().find_map(|o| {
                                    let oc: [f64; 3] = std::array::from_fn(|a| (x[a] - o.origin[a]) / o.h + 0.5 * o.nc as f64 - 0.5 * half[a]);
                                    let oi: [usize; 3] = std::array::from_fn(|a| oc[a].round().max(0.0) as usize);
                                    let on = (0..3).all(|a| (oc[a] - oi[a] as f64).abs() < 1e-6 && oc[a] >= -1e-6);
                                    (on && mag_entry(o.nc, o.ghost(), oi, k).1).then(|| {
                                        let m = o.nc + 1;
                                        o.mag[k * m * m * m + (oi[0] * m + oi[1]) * m + oi[2]]
                                    })
                                })
                            });
                            f.mag[k * nv + q] = kept.unwrap_or_else(|| prolong_mag(&pf.mag[k * pnv..(k + 1) * pnv], pn, off, c, k));
                        }
                    }
                    f.refresh_fields();
                }
                for q in 0..f.u.len() {
                    let c = [q / (nc * nc), (q / nc) % nc, q % nc];
                    let x = f.centre_of(q);
                    let kept = old.get(l).and_then(|lv| {
                        lv.iter().find_map(|o| {
                            let oq = o.cell_at(x)?;
                            let oc = [oq / (o.nc * o.nc), (oq / o.nc) % o.nc, oq % o.nc];
                            (0..3).all(|a| o.active(oc[a])).then(|| (o.u[oq], o.q[oq]))
                        })
                    });
                    match kept {
                        Some((u, qv)) => {
                            f.u[q] = u;
                            f.q[q] = qv;
                        }
                        None => {
                            let pc: [usize; 3] = std::array::from_fn(|a| off[a] + c[a] / 2);
                            let side: [usize; 3] = std::array::from_fn(|a| c[a] % 2);
                            f.u[q] = prolong(&pu, pf.nc, pc, side);
                            let guess = pf.q[pf.idx(pc[0], pc[1], pc[2])];
                            f.recover_cell(q, guess)?;
                        }
                    }
                }
                level.push(f);
            }
            fluids.push(level);
        }
        self.fluids = fluids;
        self.reset_registers();
        Ok(())
    }
}

pub mod stars;

#[cfg(test)]
mod tests;

#[cfg(test)]
mod mhd_tests;
