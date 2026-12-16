//! The failure snapshot of a refined fluid run (roadmap 0.9): when a run stops on a failed recovery or a
//! non-finite state, the offending box's whole state (every Z4c field at its points, the fluid's conserved and
//! primitive variables at its cells, with coordinates) and its parent's are written to
//! `<out>/failure_<name>_t<time>.h5` with an XDMF file beside it, together with the finest boxes' states of the last
//! few fine steps ([`FailureRing`], kept only once a horizon exists), and one line per box of its largest |Γ̃|, |K|,
//! |Θ|, |Ã_ij|, smallest α and χ, and the algebraic constraints' largest violations goes into the log
//! ([`box_diagnostics`]).
//!
//! File layout: the root's attributes `time`, `message`; one group per box state, named
//! `<role>_level<L>_box<B>` (`role` one of `failed` (the state at the failure), `parent`, `ring<k>` (k = 1 the most
//! recent fine step before the failure)), with attributes `level`, `box` (from 1), `time`, `origin_xyz` (the
//! first point), `spacing`, `cell_origin_xyz` (the first cell's centre) and datasets of shape (nz, ny, nx), z
//! slowest: the 22 Z4c fields by name (`chi`, `gt_xx` … `gt_zz`, `Khat`, `At_xx` … `At_zz`, `Theta`, `Gamma_x` …,
//! `alpha`, `beta_x` …) at the points and the fluid's `D`, `S_x`, `S_y`, `S_z`, `tau`, `rho`, `vel_x` …, `press`
//! at the cells (ghost cells included).

use crate::fluid3d::{Cons5, Prim5};
use crate::z4c::{Z4C_FIELDS, Z_ALPHA, Z_AT, Z_CHI, Z_GAM, Z_GT, Z_KHAT, Z_THETA};
use std::collections::VecDeque;
use std::path::{Path, PathBuf};

/// How many of the last fine steps the ring keeps per finest box.
pub const FAILURE_RING_STEPS: usize = 4;

/// The names of the 22 Z4c fields in the snapshot (in the order of the state).
pub const Z4C_NAMES: [&str; Z4C_FIELDS] = [
    "chi", "gt_xx", "gt_xy", "gt_xz", "gt_yy", "gt_yz", "gt_zz", "Khat", "At_xx", "At_xy", "At_xz", "At_yy", "At_yz", "At_zz", "Theta", "Gamma_x", "Gamma_y", "Gamma_z", "alpha",
    "beta_x", "beta_y", "beta_z",
];
const CONS_NAMES: [&str; 5] = ["D", "S_x", "S_y", "S_z", "tau"];
const PRIM_NAMES: [&str; 5] = ["rho", "vel_x", "vel_y", "vel_z", "press"];

/// One box's state: the spacetime at its points (point-major, `stride` values per point, the 22 Z4c fields first;
/// x slowest as in [`crate::z4c_grid::Z4cGrid`]) and the fluid at its cells.
#[derive(Clone, Debug)]
pub struct BoxState {
    pub level: usize,
    pub index: usize,
    pub t: f64,
    /// Global position of the box's centre.
    pub origin: [f64; 3],
    pub h: f64,
    /// Points per side.
    pub n: usize,
    pub z: Vec<f64>,
    /// Cells per side (n − 1).
    pub nc: usize,
    pub u: Vec<Cons5>,
    /// Primitives (empty when not kept, as in the ring).
    pub q: Vec<Prim5>,
}

impl BoxState {
    /// The state of box (l, i) of `ft` at time `t`.
    pub fn of(ft: &crate::fluid_tree::FluidTree, l: usize, i: usize, t: f64) -> Self {
        let nd = &ft.tree.levels[l][i];
        let f = &ft.fluids[l][i];
        Self { level: l, index: i, t, origin: nd.origin, h: nd.grid.h(), n: nd.grid.n(), z: nd.grid.raw().to_vec(), nc: f.nc, u: f.u.clone(), q: f.q.clone() }
    }

    fn stride(&self) -> usize {
        self.z.len() / (self.n * self.n * self.n).max(1)
    }
}

/// The finest boxes' states after each of their last [`FAILURE_RING_STEPS`] steps (oldest first), kept only when
/// switched on (the runner does once a horizon exists): a copy of each finest box per fine step.
#[derive(Clone, Debug, Default)]
pub struct FailureRing {
    pub depth: usize,
    pub entries: VecDeque<BoxState>,
}

impl FailureRing {
    pub fn new(depth: usize) -> Self {
        Self { depth, entries: VecDeque::new() }
    }

    /// Keep `s`, dropping the oldest entry of the same box beyond the depth.
    pub fn push(&mut self, s: BoxState) {
        let (l, i) = (s.level, s.index);
        self.entries.push_back(s);
        while self.entries.iter().filter(|e| e.level == l && e.index == i).count() > self.depth {
            let k = self.entries.iter().position(|e| e.level == l && e.index == i).expect("an entry");
            self.entries.remove(k);
        }
    }
}

/// A box's summary for the log: the largest |Γ̃^i|, |K| (K̂ + 2Θ), |Θ|, |Ã_ij| (component), the smallest α and χ,
/// the algebraic constraints' largest violations |det γ̃ − 1| and |γ̃^ij Ã_ij|, and the non-finite points, over its
/// points.
pub fn box_diagnostics(z: &[f64], stride: usize) -> String {
    let (mut gam, mut k, mut th, mut at, mut amin, mut cmin, mut det, mut tr, mut bad) = (0.0f64, 0.0f64, 0.0f64, 0.0f64, f64::MAX, f64::MAX, 0.0f64, 0.0f64, 0usize);
    for p in z.chunks_exact(stride) {
        if p[..Z4C_FIELDS].iter().any(|v| !v.is_finite()) {
            bad += 1;
            continue;
        }
        gam = gam.max((0..3).map(|c| p[Z_GAM + c].abs()).fold(0.0, f64::max));
        k = k.max((p[Z_KHAT] + 2.0 * p[Z_THETA]).abs());
        th = th.max(p[Z_THETA].abs());
        at = at.max((0..6).map(|c| p[Z_AT + c].abs()).fold(0.0, f64::max));
        amin = amin.min(p[Z_ALPHA]);
        cmin = cmin.min(p[Z_CHI]);
        let gt: [f64; 6] = std::array::from_fn(|c| p[Z_GT + c]);
        let a: [f64; 6] = std::array::from_fn(|c| p[Z_AT + c]);
        let d = crate::z4c::det(&gt);
        det = det.max((d - 1.0).abs());
        let gi = crate::z4c::inverse(&gt);
        let w = [1.0, 2.0, 2.0, 1.0, 2.0, 1.0];
        tr = tr.max((0..6).map(|c| w[c] * gi[c] * a[c]).sum::<f64>().abs());
    }
    format!("max |Gamma| {gam:.3e}, max |K| {k:.3e}, min alpha {amin:.4}, max |Theta| {th:.3e}, max |At| {at:.3e}, min chi {cmin:.3e}, max |det gt - 1| {det:.2e}, max |tr At| {tr:.2e}, {bad} points not finite")
}

/// One line per box of `ft` ([`box_diagnostics`]).
pub fn tree_diagnostics(ft: &crate::fluid_tree::FluidTree) -> Vec<String> {
    let mut v = Vec::new();
    for (l, level) in ft.tree.levels.iter().enumerate() {
        for (i, nd) in level.iter().enumerate() {
            let n = nd.grid.n();
            let raw = nd.grid.raw();
            let bad_cells = ft.fluids[l][i].u.iter().filter(|u| u.iter().any(|w| !w.is_finite())).count();
            v.push(format!("box ({l}, {i}), h = {}: {}; {bad_cells} fluid cells not finite", nd.grid.h(), box_diagnostics(raw, raw.len() / (n * n * n))));
        }
    }
    v
}

/// The box a failure message names (`box (l, i)`, the first such), else the first box with a non-finite value
/// (spacetime or fluid), else None.
pub fn offending_box(ft: &crate::fluid_tree::FluidTree, message: &str) -> Option<(usize, usize)> {
    let mut rest = message;
    while let Some(k) = rest.find("box (") {
        let tail = &rest[k + 5..];
        if let Some(e) = tail.find(')') {
            let mut it = tail[..e].split(',').map(|s| s.trim().parse::<usize>());
            if let (Some(Ok(l)), Some(Ok(i)), None) = (it.next(), it.next(), it.next()) {
                if l < ft.tree.levels.len() && i < ft.tree.levels[l].len() {
                    return Some((l, i));
                }
            }
        }
        rest = tail;
    }
    for (l, level) in ft.tree.levels.iter().enumerate() {
        for i in 0..level.len() {
            if level[i].grid.raw().iter().any(|v| !v.is_finite()) || ft.fluids[l][i].u.iter().flatten().any(|v| !v.is_finite()) {
                return Some((l, i));
            }
        }
    }
    None
}

/// The group name of a box state.
fn group_name(role: &str, s: &BoxState) -> String {
    format!("{role}_level{}_box{}", s.level + 1, s.index + 1)
}

/// Values of point-major `per`-component data with x slowest, reordered with z slowest (the XDMF order).
fn z_slowest<T: Copy>(n: usize, get: impl Fn(usize) -> T) -> Vec<T> {
    let mut v = Vec::with_capacity(n * n * n);
    for iz in 0..n {
        for iy in 0..n {
            for ix in 0..n {
                v.push(get((ix * n + iy) * n + iz));
            }
        }
    }
    v
}

/// Write the snapshot: `states` as (role, state); returns the HDF5 file's path. The XDMF file (same stem, `.xmf`)
/// describes every state as a uniform grid of points (the spacetime) and one of cells (the fluid).
pub fn write_snapshot(dir: &Path, name: &str, t: f64, message: &str, states: &[(String, BoxState)]) -> Result<PathBuf, String> {
    use hdf5_pure::{AttrValue, FileBuilder};
    std::fs::create_dir_all(dir).map_err(|e| format!("{}: {e}", dir.display()))?;
    let stem = format!("failure_{name}_t{t:.3}");
    let h5 = dir.join(format!("{stem}.h5"));
    let mut fb = FileBuilder::new();
    fb.set_attr("time", AttrValue::F64(t));
    fb.set_attr("message", AttrValue::String(message.to_string()));
    let mut xml = String::from("<?xml version=\"1.0\" ?>\n<!DOCTYPE Xdmf SYSTEM \"Xdmf.dtd\" []>\n<Xdmf Version=\"2.0\">\n <Domain>\n");
    let file = format!("{stem}.h5");
    for (role, s) in states {
        let gname = group_name(role, s);
        let (n, nc, st) = (s.n, s.nc, s.stride());
        let x0: [f64; 3] = std::array::from_fn(|a| s.origin[a] - 0.5 * (n - 1) as f64 * s.h);
        let c0: [f64; 3] = std::array::from_fn(|a| s.origin[a] + (0.5 - 0.5 * nc as f64) * s.h);
        let mut g = fb.create_group(&gname);
        g.set_attr("level", AttrValue::I64(s.level as i64 + 1));
        g.set_attr("box", AttrValue::I64(s.index as i64 + 1));
        g.set_attr("time", AttrValue::F64(s.t));
        g.set_attr("origin_xyz", AttrValue::F64Array(x0.to_vec()));
        g.set_attr("cell_origin_xyz", AttrValue::F64Array(c0.to_vec()));
        g.set_attr("spacing", AttrValue::F64(s.h));
        let pshape = vec![n as u64; 3];
        let cshape = vec![nc as u64; 3];
        for (f, fname) in Z4C_NAMES.iter().enumerate() {
            let v = z_slowest(n, |p| s.z[p * st + f]);
            g.create_dataset(fname).with_f64_data(&v).with_shape(&pshape);
        }
        if s.u.len() == nc * nc * nc {
            for (c, fname) in CONS_NAMES.iter().enumerate() {
                let v = z_slowest(nc, |p| s.u[p][c]);
                g.create_dataset(fname).with_f64_data(&v).with_shape(&cshape);
            }
        }
        if s.q.len() == nc * nc * nc {
            for (c, fname) in PRIM_NAMES.iter().enumerate() {
                let v = z_slowest(nc, |p| s.q[p][c]);
                g.create_dataset(fname).with_f64_data(&v).with_shape(&cshape);
            }
        }
        fb.add_group(g.finish());
        // XDMF: the points, and the cells as a grid of nc + 1 nodes with cell-centred attributes
        let grid = |x: &mut String, label: &str, nodes: usize, org: [f64; 3], center: &str, names: &[&str], dims: usize| {
            *x += &format!("  <Grid Name=\"{gname}_{label}\" GridType=\"Uniform\">\n   <Time Value=\"{:?}\" />\n", s.t);
            *x += &format!("   <Topology TopologyType=\"3DCoRectMesh\" Dimensions=\"{nodes} {nodes} {nodes}\" />\n");
            *x += "   <Geometry GeometryType=\"ORIGIN_DXDYDZ\">\n";
            *x += &format!("    <DataItem Dimensions=\"3\" NumberType=\"Float\" Precision=\"8\" Format=\"XML\">{:?} {:?} {:?}</DataItem>\n", org[2], org[1], org[0]);
            *x += &format!("    <DataItem Dimensions=\"3\" NumberType=\"Float\" Precision=\"8\" Format=\"XML\">{:?} {:?} {:?}</DataItem>\n", s.h, s.h, s.h);
            *x += "   </Geometry>\n";
            for f in names {
                *x += &format!("   <Attribute Name=\"{f}\" AttributeType=\"Scalar\" Center=\"{center}\">\n");
                *x += &format!("    <DataItem Dimensions=\"{dims} {dims} {dims}\" NumberType=\"Float\" Precision=\"8\" Format=\"HDF\">{file}:/{gname}/{f}</DataItem>\n");
                *x += "   </Attribute>\n";
            }
            *x += "  </Grid>\n";
        };
        grid(&mut xml, "points", n, x0, "Node", &Z4C_NAMES, n);
        let mut cell_names: Vec<&str> = Vec::new();
        if s.u.len() == nc * nc * nc {
            cell_names.extend(CONS_NAMES);
        }
        if s.q.len() == nc * nc * nc {
            cell_names.extend(PRIM_NAMES);
        }
        if !cell_names.is_empty() {
            let corner: [f64; 3] = std::array::from_fn(|a| c0[a] - 0.5 * s.h);
            grid(&mut xml, "cells", nc + 1, corner, "Cell", &cell_names, nc);
        }
    }
    xml += " </Domain>\n</Xdmf>\n";
    std::fs::write(&h5, fb.finish().map_err(|e| format!("HDF5: {e}"))?).map_err(|e| format!("{}: {e}", h5.display()))?;
    let xmf = dir.join(format!("{stem}.xmf"));
    std::fs::write(&xmf, xml).map_err(|e| format!("{}: {e}", xmf.display()))?;
    Ok(h5)
}

/// The snapshot of a failed refined fluid run: the offending box ([`offending_box`]) and its parent from `ft` (the
/// state at the failure), and the `ring`'s states (most recent first); the boxes' summaries ([`tree_diagnostics`])
/// go to `log`. Returns the file written, or None if no box could be named.
pub fn snapshot_failure(dir: &Path, name: &str, t: f64, message: &str, ft: &crate::fluid_tree::FluidTree, ring: &[BoxState], log: &mut dyn FnMut(&str)) -> Result<Option<PathBuf>, String> {
    for line in tree_diagnostics(ft) {
        log(&format!("{name}: at the failure, {line}"));
    }
    let Some((l, i)) = offending_box(ft, message) else {
        return Ok(None);
    };
    let mut states = vec![("failed".to_string(), BoxState::of(ft, l, i, t))];
    if l > 0 {
        states.push(("parent".to_string(), BoxState::of(ft, l - 1, ft.tree.levels[l][i].parent, t)));
    }
    for (k, s) in ring.iter().rev().enumerate() {
        states.push((format!("ring{}", k + 1), s.clone()));
    }
    let path = write_snapshot(dir, name, t, message, &states)?;
    log(&format!("{name}: failure snapshot of box ({l}, {i}), its parent and {} earlier fine-step states written to {}", ring.len(), path.display()));
    Ok(Some(path))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ring_keeps_the_last_steps_of_each_box() {
        let s = |l: usize, i: usize, t: f64| BoxState { level: l, index: i, t, origin: [0.0; 3], h: 1.0, n: 2, z: vec![0.0; 8 * Z4C_FIELDS], nc: 1, u: vec![[0.0; 5]], q: Vec::new() };
        let mut r = FailureRing::new(2);
        for k in 0..5 {
            r.push(s(3, 0, k as f64));
            r.push(s(3, 1, k as f64));
        }
        let times: Vec<(usize, f64)> = r.entries.iter().map(|e| (e.index, e.t)).collect();
        assert_eq!(times, vec![(0, 3.0), (1, 3.0), (0, 4.0), (1, 4.0)]);
    }

    #[test]
    fn diagnostics_of_flat_space() {
        let mut p = [0.0; Z4C_FIELDS];
        p[Z_CHI] = 1.0;
        p[Z_GT] = 1.0;
        p[Z_GT + 3] = 1.0;
        p[Z_GT + 5] = 1.0;
        p[Z_ALPHA] = 1.0;
        let mut z: Vec<f64> = p.iter().copied().cycle().take(3 * Z4C_FIELDS).collect();
        z[Z4C_FIELDS + Z_THETA] = -0.5;
        z[2 * Z4C_FIELDS + Z_ALPHA] = f64::NAN;
        let d = box_diagnostics(&z, Z4C_FIELDS);
        assert!(d.contains("max |Theta| 5.000e-1") && d.contains("min alpha 1.0000") && d.contains("1 points not finite") && d.contains("max |det gt - 1| 0.00e0"), "{d}");
    }
}
