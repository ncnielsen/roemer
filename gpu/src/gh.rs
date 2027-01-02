//! The generalized harmonic (GH) formulation on the GPU: [`GpuGhGrid`] steps one
//! [`GhGrid`] (periodic, radiative or fixed band, with excision) and [`GpuGhTree`] a [`GhTree`] (Berger–Oliger
//! refinement with the band filled and the children restricted on the device), each step on the card and computationally equivalent
//! to the processor's (identical to the last bit; kernels in `gh.cu`, those of sixth order in `gh_sixth.cu`: the processor's operations in its order, no fused multiply-add).
//!
//! What stays on the processor: the layout (moving a box, a new excision mask), done on the host tree and uploaded
//! again (rare events: a box moves by a whole parent cell). The interpolation weights of the bands and the refill
//! weights of the excised shells are computed on the host with the processor's own functions and uploaded.
//!
//! Layout: point-major as on the processor (24 values per point), not the structure of arrays of the Z4c kernels:
//! simpler to keep equal; the coalescing of the Z4c layout is left for later.

use crate::Gpu;
use crate::device::{self, CudaFunction, CudaSlice, LaunchConfig, PushKernelArg};
use crate::step::{CardBoxes, execute};
use roemer_core::mesh::join::JoinOrder;
use roemer_core::mesh::place;
use roemer_core::mesh::refinement::RESTRICT_MARGIN;
use roemer_core::mesh::step::{BoxId, NODES, Plan, WEIGHTS};
use roemer_core::spacetime::gh::equations::NF;
use roemer_core::spacetime::gh::grid::SIXTH_ORDER;
use roemer_core::spacetime::gh::stencils::{CENTRED, FULL};
use roemer_core::spacetime::gh::tree::GhTree;
use roemer_core::spacetime::gh::{GhBoundary, GhGrid, GhParams};

/// The kernel source.
pub(crate) const GH_SRC: &str = include_str!("gh.cu");
/// The same with the kernels of sixth order.
pub(crate) const GH_SIXTH_SRC: &str = concat!(include_str!("gh.cu"), include_str!("gh_sixth.cu"));
const KERNELS: [&str; 8] = [
    "gh_rhs",
    "gh_radiative",
    "gh_stage",
    "gh_final",
    "gh_refill",
    "gh_band",
    "gh_restrict",
    "gh_copy",
];

/// The same with the equations at a point printed from the processor's, for the gauge of `p`. No run takes it until it has been measured on both kinds of
/// card (rebuild_equations_others.md, section 7).
#[cfg(test)]
pub(crate) fn printed_source(p: &GhParams) -> String {
    format!(
        "#define GH_PRINTED\n{GH_SRC}\n{}",
        roemer_core::spacetime::card::harmonic_function(p).source
    )
}

fn err(e: device::DriverError) -> String {
    format!("{e:?}")
}

fn blocks(len: usize) -> LaunchConfig {
    let threads = 128u32;
    LaunchConfig {
        grid_dim: (len.div_ceil(threads as usize).max(1) as u32, 1, 1),
        block_dim: (threads, 1, 1),
        shared_mem_bytes: 0,
    }
}

/// The compiled kernels.
struct Kernels {
    rhs: CudaFunction,
    radiative: CudaFunction,
    stage: CudaFunction,
    fin: CudaFunction,
    refill: CudaFunction,
    band: CudaFunction,
    restrict: CudaFunction,
    copy: CudaFunction,
}

/// A system evolved on these grids: its kernel source (gh.cu with the system's field count, and its right-hand side),
/// the name of the right-hand side, its parameter block and the number of fields.
pub(crate) struct Source<'a> {
    pub src: &'a str,
    pub rhs: &'a str,
    pub prm: Vec<f64>,
    pub nf: usize,
    pub orders: Orders,
}

/// What the kernels are of sixth order in.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub(crate) struct Orders {
    /// The differences.
    pub sixth: bool,
    pub join: JoinOrder,
}

impl Orders {
    fn of(tree: &GhTree) -> Self {
        Self {
            sixth: tree.sixth_order(),
            join: tree.join_order(),
        }
    }

    /// An error if a grid or a tree has other orders than these kernels.
    fn check(self, asked: Self) -> Result<(), String> {
        if self == asked {
            return Ok(());
        }
        let points = asked.join.points();
        Err(match asked.sixth {
            true if !self.sixth => {
                format!("{SIXTH_ORDER} are not in these programs of the graphics card")
            }
            false if self.sixth => {
                "these programs of the graphics card have differences of sixth order only".into()
            }
            _ => format!("these programs of the graphics card have no joins of {points} points"),
        })
    }
}

impl Source<'_> {
    fn gh(p: &GhParams, eps_ko: f64, shift_term: bool, orders: Orders) -> Self {
        let mut prm = packed(p, eps_ko).to_vec();
        prm.push(f64::from(u8::from(shift_term)));
        Self {
            src: if orders == Orders::default() {
                GH_SRC
            } else {
                GH_SIXTH_SRC
            },
            rhs: if orders.sixth { "gh_rhs6" } else { KERNELS[0] },
            prm,
            nf: NF,
            orders,
        }
    }
}

fn kernels(gpu: &Gpu, sys: &Source) -> Result<Kernels, String> {
    let band = match sys.orders.join {
        JoinOrder::Six => "gh_band6",
        _ => "gh_band",
    };
    let names = KERNELS.map(|n| match n {
        "gh_rhs" => sys.rhs,
        "gh_band" => band,
        n => n,
    });
    let k = gpu.load_named(sys.src, &names)?;
    Ok(Kernels {
        rhs: k.get(sys.rhs)?,
        radiative: k.get("gh_radiative")?,
        stage: k.get("gh_stage")?,
        fin: k.get("gh_final")?,
        refill: k.get("gh_refill")?,
        band: k.get(band)?,
        restrict: k.get("gh_restrict")?,
        copy: k.get("gh_copy")?,
    })
}

/// One grid on the device: its state, the RK4 buffers, the availability codes and the refill lists.
struct DevGrid {
    nf: usize,
    dims: [usize; 3],
    h: f64,
    boundary: GhBoundary,
    /// Points of the outer band.
    edge: usize,
    y: CudaSlice<f64>,
    y0: CudaSlice<f64>,
    k: [CudaSlice<f64>; 4],
    codes: CudaSlice<u32>,
    refill_pts: CudaSlice<i64>,
    refill_src: CudaSlice<i64>,
    refill_w: CudaSlice<f64>,
    refills: usize,
    /// Simple excision: (point, source) of the copied time derivatives.
    copy_pts: CudaSlice<i64>,
    copy_src: CudaSlice<i64>,
    copy_w: CudaSlice<f64>,
    copies: usize,
}

impl DevGrid {
    fn new(gpu: &Gpu, g: &GhGrid, nf: usize) -> Result<Self, String> {
        if g.boundary() == GhBoundary::ConstraintPreserving {
            return Err("the constraint-preserving edge runs on the processor only".into());
        }
        if g.nf() != nf {
            return Err(format!(
                "these GPU kernels evolve {nf} fields, the grid has {}",
                g.nf()
            ));
        }
        let s = &gpu.stream;
        let len = g.raw().len();
        let codes: Vec<u32> = g
            .codes()
            .map_or_else(|| vec![FULL | CENTRED; g.npts()], |c| c.to_vec());
        let r = g.refill_list();
        let pts: Vec<i64> = r.iter().map(|x| x.point as i64).collect();
        let src: Vec<i64> = r
            .iter()
            .flat_map(|x| x.src.iter().map(|&v| v as i64))
            .collect();
        let w: Vec<f64> = r.iter().flat_map(|x| x.w).collect();
        let cp: Vec<i64> = g.copy_list().iter().map(|c| c.point as i64).collect();
        let cs: Vec<i64> = g
            .copy_list()
            .iter()
            .flat_map(|c| c.src.map(|v| v as i64))
            .collect();
        let cw: Vec<f64> = g.copy_list().iter().flat_map(|c| c.w).collect();
        let up_i = |v: &[i64]| {
            if v.is_empty() {
                s.alloc_zeros::<i64>(1)
            } else {
                s.clone_htod(v)
            }
        };
        Ok(Self {
            nf,
            dims: g.dims(),
            h: g.h(),
            boundary: g.boundary(),
            edge: g.band(),
            y: s.clone_htod(g.raw()).map_err(err)?,
            y0: s.alloc_zeros::<f64>(len).map_err(err)?,
            k: [
                s.alloc_zeros::<f64>(len).map_err(err)?,
                s.alloc_zeros::<f64>(len).map_err(err)?,
                s.alloc_zeros::<f64>(len).map_err(err)?,
                s.alloc_zeros::<f64>(len).map_err(err)?,
            ],
            codes: s.clone_htod(&codes).map_err(err)?,
            refill_pts: up_i(&pts).map_err(err)?,
            refill_src: up_i(&src).map_err(err)?,
            refill_w: if w.is_empty() {
                s.alloc_zeros::<f64>(1)
            } else {
                s.clone_htod(&w)
            }
            .map_err(err)?,
            refills: r.len(),
            copy_pts: up_i(&cp).map_err(err)?,
            copy_src: up_i(&cs).map_err(err)?,
            copy_w: if cw.is_empty() {
                s.alloc_zeros::<f64>(1)
            } else {
                s.clone_htod(&cw)
            }
            .map_err(err)?,
            copies: cp.len(),
        })
    }

    fn len(&self) -> usize {
        self.dims[0] * self.dims[1] * self.dims[2] * self.nf
    }

    /// k[which] = rhs(y).
    fn rhs(
        &mut self,
        gpu: &Gpu,
        kr: &Kernels,
        which: usize,
        prm: &CudaSlice<f64>,
    ) -> Result<(), String> {
        let [nx, ny, nz] = self.dims.map(|v| v as i32);
        let periodic = (self.boundary == GhBoundary::Periodic) as i32;
        let band = self.edge as i32;
        let npts = self.dims[0] * self.dims[1] * self.dims[2];
        {
            let mut b = gpu.stream.launch_builder(&kr.rhs);
            b.arg(&self.y);
            b.arg(&mut self.k[which]);
            b.arg(&self.codes);
            b.arg(&nx);
            b.arg(&ny);
            b.arg(&nz);
            b.arg(&periodic);
            b.arg(&band);
            b.arg(&self.h);
            b.arg(prm);
            unsafe { b.launch(blocks(npts)) }.map_err(err)?;
        }
        if self.copies > 0 {
            let n = self.copies;
            let count = n as i64;
            let mut b = gpu.stream.launch_builder(&kr.copy);
            b.arg(&mut self.k[which]);
            b.arg(&self.copy_pts);
            b.arg(&self.copy_src);
            b.arg(&self.copy_w);
            b.arg(&count);
            unsafe { b.launch(blocks(n * self.nf)) }.map_err(err)?;
        }
        if self.boundary == GhBoundary::Radiative {
            let mut b = gpu.stream.launch_builder(&kr.radiative);
            b.arg(&self.y);
            b.arg(&mut self.k[which]);
            b.arg(&nx);
            b.arg(&ny);
            b.arg(&nz);
            b.arg(&band);
            b.arg(&self.h);
            unsafe { b.launch(blocks(npts)) }.map_err(err)?;
        }
        Ok(())
    }

    /// y = y0 + c·k[which].
    fn stage(&mut self, gpu: &Gpu, kr: &Kernels, which: usize, c: f64) -> Result<(), String> {
        let n = self.len();
        let len = n as i64;
        let mut b = gpu.stream.launch_builder(&kr.stage);
        b.arg(&self.y0);
        b.arg(&self.k[which]);
        b.arg(&mut self.y);
        b.arg(&c);
        b.arg(&len);
        unsafe { b.launch(blocks(n)) }.map(|_| ()).map_err(err)
    }

    fn finish(&mut self, gpu: &Gpu, kr: &Kernels, dt: f64) -> Result<(), String> {
        let n = self.len();
        let len = n as i64;
        let mut b = gpu.stream.launch_builder(&kr.fin);
        b.arg(&self.y0);
        b.arg(&self.k[0]);
        b.arg(&self.k[1]);
        b.arg(&self.k[2]);
        b.arg(&self.k[3]);
        b.arg(&mut self.y);
        b.arg(&dt);
        b.arg(&len);
        unsafe { b.launch(blocks(n)) }.map(|_| ()).map_err(err)
    }

    fn refill(&mut self, gpu: &Gpu, kr: &Kernels) -> Result<(), String> {
        if self.refills == 0 {
            return Ok(());
        }
        let n = self.refills;
        let count = n as i64;
        let mut b = gpu.stream.launch_builder(&kr.refill);
        b.arg(&mut self.y);
        b.arg(&self.refill_pts);
        b.arg(&self.refill_src);
        b.arg(&self.refill_w);
        b.arg(&count);
        unsafe { b.launch(blocks(n)) }.map(|_| ()).map_err(err)
    }

    /// Keep the state before a step in y0.
    fn begin(&mut self, gpu: &Gpu) -> Result<(), String> {
        std::mem::swap(&mut self.y, &mut self.y0);
        gpu.stream.memcpy_dtod(&self.y0, &mut self.y).map_err(err)
    }

    /// The rates of y, those of `stage` of a step by dt, and the next stage's y (after the last: the new state).
    fn rk4_stage(
        &mut self,
        gpu: &Gpu,
        kr: &Kernels,
        stage: usize,
        dt: f64,
        prm: &CudaSlice<f64>,
    ) -> Result<(), String> {
        self.rhs(gpu, kr, stage, prm)?;
        if stage + 1 < WEIGHTS.len() {
            self.stage(gpu, kr, stage, NODES[stage + 1] * dt)
        } else {
            self.finish(gpu, kr, dt)
        }
    }
}

/// The kernels' parameter block: [`GhParams::packed`] with ε_KO in the last slot.
fn packed(p: &GhParams, eps_ko: f64) -> [f64; 8] {
    let mut v = p.packed();
    v[7] = eps_ko;
    v
}

/// One GH grid stepped on the GPU (computationally equivalent to [`GhGrid::step_rk4`]).
pub struct GpuGhGrid {
    gpu: Gpu,
    kr: Kernels,
    g: DevGrid,
    prm: CudaSlice<f64>,
}

impl GpuGhGrid {
    /// Upload the grid (state, excision mask and refill lists).
    pub fn new(grid: &GhGrid, params: &GhParams, eps_ko: f64) -> Result<Self, String> {
        let orders = Orders {
            sixth: grid.sixth_order(),
            ..Orders::default()
        };
        Self::with_source(
            grid,
            &Source::gh(params, eps_ko, grid.shift_term(), orders),
        )
    }

    pub(crate) fn with_source(grid: &GhGrid, sys: &Source) -> Result<Self, String> {
        sys.orders.check(Orders {
            sixth: grid.sixth_order(),
            ..sys.orders
        })?;
        let gpu = Gpu::new()?;
        let kr = kernels(&gpu, sys)?;
        let g = DevGrid::new(&gpu, grid, sys.nf)?;
        let prm = gpu.stream.clone_htod(&sys.prm).map_err(err)?;
        Ok(Self { gpu, kr, g, prm })
    }

    /// One RK4 step by dt (the parameters given at [`Self::new`]).
    pub fn step(&mut self, dt: f64) -> Result<(), String> {
        execute(Plan::one_box(), dt, &mut OneGh(self))
    }

    /// The right-hand side of the current state ([`GhGrid::rhs`]), copied to the host.
    pub fn rhs(&mut self) -> Result<Vec<f64>, String> {
        self.g.rhs(&self.gpu, &self.kr, 0, &self.prm)?;
        self.gpu.stream.clone_dtoh(&self.g.k[0]).map_err(err)
    }

    /// Copy the state into `grid` (same layout).
    pub fn download(&self, grid: &mut GhGrid) -> Result<(), String> {
        self.gpu
            .stream
            .memcpy_dtoh(&self.g.y, grid.raw_mut())
            .map_err(err)?;
        self.gpu.stream.synchronize().map_err(err)
    }
}

/// One grid for [`execute`].
struct OneGh<'a>(&'a mut GpuGhGrid);

impl CardBoxes for OneGh<'_> {
    fn begin(&mut self, _b: BoxId) -> Result<(), String> {
        self.0.g.begin(&self.0.gpu)
    }
    fn stage(&mut self, _b: BoxId, stage: usize, dt: f64) -> Result<(), String> {
        let GpuGhGrid { gpu, kr, g, prm } = &mut *self.0;
        g.rk4_stage(gpu, kr, stage, dt, prm)
    }
    fn finish(&mut self, _b: BoxId) -> Result<(), String> {
        self.0.g.refill(&self.0.gpu, &self.0.kr)
    }
}

/// A child's band: its points, the parent's interpolation bases and weights.
struct Band {
    pt: CudaSlice<i64>,
    base: CudaSlice<i64>,
    wt: CudaSlice<f64>,
    count: usize,
}

/// A child's restriction into its parent: parent and child point indices.
struct Restriction {
    dst: CudaSlice<i64>,
    src: CudaSlice<i64>,
    count: usize,
}

struct DevNode {
    g: DevGrid,
    parent: usize,
    older: Option<CudaSlice<f64>>,
    band: Option<Band>,
    restriction: Option<Restriction>,
}

/// A GH refinement tree stepped on the GPU (computationally equivalent to [`GhTree::step`]). Level 0's band evolves by its own
/// condition (radiative, or fixed values left as they are).
pub struct GpuGhTree {
    gpu: Gpu,
    kr: Kernels,
    nf: usize,
    nodes: Vec<Vec<DevNode>>,
    prm: CudaSlice<f64>,
    orders: Orders,
    /// What the last step did, in order.
    plan: Option<Plan>,
    pub t: f64,
}

/// The band of a child (in the order of [`GhTree::fill_band`]).
fn band_tables(
    child: &GhGrid,
    parent: &GhGrid,
    join: JoinOrder,
) -> (Vec<i64>, Vec<i64>, Vec<f64>) {
    let (n, width) = (child.n(), child.band());
    let (mut pt, mut base, mut wt) = (Vec::new(), Vec::new(), Vec::new());
    for ix in 0..n {
        for iy in 0..n {
            for iz in 0..n {
                let edge = [ix, iy, iz].iter().any(|&i| i < width || i >= n - width);
                if !edge {
                    continue;
                }
                let xg = child.point(ix, iy, iz);
                pt.push(child.index(ix, iy, iz) as i64);
                for a in 0..3 {
                    let (b, wa) = join
                        .stencil(xg[a] - parent.origin[a], parent.n(), parent.h())
                        .expect("a refined box must lie inside its parent");
                    base.push(b as i64);
                    wt.extend_from_slice(&wa[..join.points()]);
                }
            }
        }
    }
    (pt, base, wt)
}

/// The restriction of a child into its parent (as [`GhTree::restrict`]).
fn restriction_tables(parent: &GhGrid, child: &GhGrid) -> (Vec<i64>, Vec<i64>) {
    let (nc, np) = (child.n(), parent.n());
    let off: [usize; 3] = place::first_point(
        np,
        nc,
        place::nearest(parent.origin, child.origin, parent.h()),
    )
    .map(|v| v as usize);
    let lo = RESTRICT_MARGIN + (RESTRICT_MARGIN % 2);
    let (mut dst, mut src) = (Vec::new(), Vec::new());
    for cx in (lo..nc - lo).step_by(2) {
        for cy in (lo..nc - lo).step_by(2) {
            for cz in (lo..nc - lo).step_by(2) {
                src.push(child.index(cx, cy, cz) as i64);
                dst.push(parent.index(off[0] + cx / 2, off[1] + cy / 2, off[2] + cz / 2) as i64);
            }
        }
    }
    (dst, src)
}

impl GpuGhTree {
    /// Upload the tree (states, older states, masks, band and restriction tables).
    pub fn new(tree: &GhTree, params: &GhParams, eps_ko: f64) -> Result<Self, String> {
        Self::with_source(
            tree,
            &Source::gh(
                params,
                eps_ko,
                tree.levels[0][0].grid.shift_term(),
                Orders::of(tree),
            ),
        )
    }

    pub(crate) fn with_source(tree: &GhTree, sys: &Source) -> Result<Self, String> {
        sys.orders.check(Orders::of(tree))?;
        let gpu = Gpu::new()?;
        let kr = kernels(&gpu, sys)?;
        let prm = gpu.stream.clone_htod(&sys.prm).map_err(err)?;
        let mut me = Self {
            gpu,
            kr,
            nf: sys.nf,
            nodes: Vec::new(),
            prm,
            orders: sys.orders,
            plan: None,
            t: tree.t,
        };
        me.upload(tree)?;
        Ok(me)
    }

    /// Upload the whole tree again (after the host moved a box or changed the excision).
    pub fn upload(&mut self, tree: &GhTree) -> Result<(), String> {
        self.orders.check(Orders::of(tree))?;
        let s = self.gpu.stream.clone();
        let mut nodes = Vec::new();
        for (l, level) in tree.levels.iter().enumerate() {
            let mut out = Vec::new();
            for node in level {
                let g = DevGrid::new(&self.gpu, &node.grid, self.nf)?;
                let older = match node.older() {
                    Some(o) => Some(s.clone_htod(o).map_err(err)?),
                    None => None,
                };
                let (band, restriction) = if l == 0 {
                    (None, None)
                } else {
                    let parent = &tree.levels[l - 1][node.parent].grid;
                    let (pt, base, wt) = band_tables(&node.grid, parent, self.orders.join);
                    let (dst, src) = restriction_tables(parent, &node.grid);
                    (
                        Some(Band {
                            count: pt.len(),
                            pt: s.clone_htod(&pt).map_err(err)?,
                            base: s.clone_htod(&base).map_err(err)?,
                            wt: s.clone_htod(&wt).map_err(err)?,
                        }),
                        Some(Restriction {
                            count: dst.len(),
                            dst: s.clone_htod(&dst).map_err(err)?,
                            src: s.clone_htod(&src).map_err(err)?,
                        }),
                    )
                };
                out.push(DevNode {
                    g,
                    parent: node.parent,
                    older,
                    band,
                    restriction,
                });
            }
            nodes.push(out);
        }
        self.nodes = nodes;
        self.t = tree.t;
        Ok(())
    }

    /// Copy states and older states into `tree` (same layout).
    pub fn download(&self, tree: &mut GhTree) -> Result<(), String> {
        let s = &self.gpu.stream;
        for (l, level) in self.nodes.iter().enumerate() {
            for (i, node) in level.iter().enumerate() {
                let host = &mut tree.levels[l][i];
                s.memcpy_dtoh(&node.g.y, host.grid.raw_mut()).map_err(err)?;
                host.set_older(match &node.older {
                    Some(o) => Some(s.clone_dtoh(o).map_err(err)?),
                    None => None,
                });
            }
        }
        s.synchronize().map_err(err)?;
        tree.t = self.t;
        Ok(())
    }

    /// The band of `child` from the parent states at time fraction s.
    #[allow(clippy::too_many_arguments)]
    fn fill_band(
        gpu: &Gpu,
        kr: &Kernels,
        child: &mut DevGrid,
        band: &Band,
        old: &CudaSlice<f64>,
        new: &CudaSlice<f64>,
        older: Option<&CudaSlice<f64>>,
        pn: usize,
        s: f64,
    ) -> Result<(), String> {
        let (w_older, w_old, w_new) = match older {
            Some(_) => (0.5 * s * (s - 1.0), 1.0 - s * s, 0.5 * s * (s + 1.0)),
            None => (0.0, 1.0 - s, s),
        };
        let has_older = older.is_some() as i32;
        let (pn, count) = (pn as i64, band.count as i64);
        let mut b = gpu.stream.launch_builder(&kr.band);
        b.arg(&mut child.y);
        b.arg(&band.pt);
        b.arg(&band.base);
        b.arg(&band.wt);
        b.arg(old);
        b.arg(new);
        b.arg(older.unwrap_or(old));
        b.arg(&has_older);
        b.arg(&pn);
        b.arg(&w_older);
        b.arg(&w_old);
        b.arg(&w_new);
        b.arg(&count);
        unsafe { b.launch(blocks(band.count * child.nf)) }
            .map(|_| ())
            .map_err(err)
    }

    /// One step of level 0 by dt ([`GhTree::step`]).
    pub fn step(&mut self, dt: f64) -> Result<(), String> {
        let mut plan = self.plan.take();
        let parents = self
            .nodes
            .iter()
            .map(|l| l.iter().map(|b| b.parent).collect())
            .collect();
        execute(Plan::kept(&mut plan, parents), dt, self)?;
        self.plan = plan;
        self.t += dt;
        Ok(())
    }

    /// Wait until the card has finished.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn synchronize(&self) -> Result<(), String> {
        self.gpu.stream.synchronize().map_err(err)
    }
}

/// While its children step, a box holds its state before the step in y0 and its state after it in k[0], which nothing needs until its next step.
impl CardBoxes for GpuGhTree {
    fn begin(&mut self, b: BoxId) -> Result<(), String> {
        self.nodes[b.level][b.index].g.begin(&self.gpu)
    }
    fn stage(&mut self, b: BoxId, stage: usize, dt: f64) -> Result<(), String> {
        self.nodes[b.level][b.index]
            .g
            .rk4_stage(&self.gpu, &self.kr, stage, dt, &self.prm)
    }
    fn finish(&mut self, b: BoxId) -> Result<(), String> {
        self.nodes[b.level][b.index].g.refill(&self.gpu, &self.kr)
    }
    fn band(&mut self, b: BoxId, p: BoxId, at: f64) -> Result<(), String> {
        let (up, here) = self.nodes.split_at_mut(b.level);
        let (p, DevNode { g, older, band, .. }) = (&up[p.level][p.index].g, &mut here[0][b.index]);
        Self::fill_band(
            &self.gpu,
            &self.kr,
            g,
            band.as_ref().ok_or("a refined box has a band")?,
            &p.y0,
            &p.k[0],
            older.as_ref(),
            p.dims[0],
            at,
        )
    }
    fn keep(&mut self, b: BoxId) -> Result<(), String> {
        let DevGrid { y, k, .. } = &mut self.nodes[b.level][b.index].g;
        self.gpu.stream.memcpy_dtod(&*y, &mut k[0]).map_err(err)
    }
    fn hand(&mut self, b: BoxId, p: BoxId) -> Result<(), String> {
        let s = self.gpu.stream.clone();
        let (up, here) = self.nodes.split_at_mut(b.level);
        let (before, older) = (&up[p.level][p.index].g.y0, &mut here[0][b.index].older);
        if older.is_none() {
            *older = Some(s.alloc_zeros::<f64>(before.len()).map_err(err)?);
        }
        s.memcpy_dtod(before, older.as_mut().expect("allocated"))
            .map_err(err)
    }
    fn inject(&mut self, b: BoxId, p: BoxId) -> Result<(), String> {
        let (up, here) = self.nodes.split_at_mut(b.level);
        let (p, c) = (&mut up[p.level][p.index].g, &here[0][b.index]);
        let r = c.restriction.as_ref().ok_or("a refined box restricts")?;
        let count = r.count as i64;
        let mut k = self.gpu.stream.launch_builder(&self.kr.restrict);
        k.arg(&mut p.y)
            .arg(&c.g.y)
            .arg(&r.dst)
            .arg(&r.src)
            .arg(&count);
        unsafe { k.launch(blocks(r.count * self.nf)) }
            .map(|_| ())
            .map_err(err)
    }
}

impl roemer_core::spacetime::gh::run::GhStepper for GpuGhTree {
    fn step(&mut self, dt: f64) -> Result<(), String> {
        GpuGhTree::step(self, dt)
    }
    fn download(&mut self, tree: &mut GhTree) -> Result<(), String> {
        GpuGhTree::download(self, tree)
    }
    fn upload(&mut self, tree: &GhTree) -> Result<(), String> {
        GpuGhTree::upload(self, tree)
    }
}

/// The GPU for GH run files (`[device] kind = "gpu"`): pass to `roemer_core::spacetime::gh::run::run`.
#[derive(Clone, Copy, Debug, Default)]
pub struct GhGpu;

impl roemer_core::spacetime::gh::run::GhDevice for GhGpu {
    fn stepper(
        &self,
        tree: &GhTree,
        params: &GhParams,
        eps_ko: f64,
    ) -> Result<Box<dyn roemer_core::spacetime::gh::run::GhStepper>, String> {
        Ok(Box::new(GpuGhTree::new(tree, params, eps_ko)?))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::gpu_available;
    use roemer_core::spacetime::gh::Excision;
    use roemer_core::spacetime::gh::data::{self, KerrSchild};
    use roemer_core::spacetime::gh::testbeds::{GhTestbed, initial_grid};

    fn same(label: &str, a: &[f64], b: &[f64]) {
        let bad = a
            .iter()
            .zip(b)
            .filter(|(x, y)| x.to_bits() != y.to_bits())
            .count();
        assert_eq!(bad, 0, "{label}: {bad} of {} values differ", a.len());
    }

    /// Programs of one order refuse grids and trees of another, before anything is asked of a card.
    #[test]
    fn programs_of_another_order_are_refused() {
        let p = GhParams::default();
        let four = initial_grid(GhTestbed::GaugeWave { amplitude: 0.1 }, 1);
        let mut six = four.clone();
        six.set_sixth_order(true).unwrap();
        let with = |sixth, join| Source::gh(&p, 0.1, false, Orders { sixth, join });
        let cases = [
            (&six, with(false, JoinOrder::Four), SIXTH_ORDER),
            (&four, with(true, JoinOrder::Four), "sixth order only"),
        ];
        for (grid, source, words) in cases {
            let e = GpuGhGrid::with_source(grid, &source).err().unwrap();
            assert!(e.contains(words) && e.contains("graphics card"), "{e}");
        }
        let mut tree = GhTree::nested(33, 0.2, 2, [0.0; 3], GhBoundary::Fixed).unwrap();
        tree.set_join_order(JoinOrder::Six).unwrap();
        let e = GpuGhTree::with_source(&tree, &with(false, JoinOrder::Four))
            .err()
            .unwrap();
        assert!(e.contains("no joins of 6 points"), "{e}");
    }

    /// GH5: GH1's gauge wave with differences of sixth order, and a hole at rest on a cube with a fixed edge, with and without the shift term and
    /// the dissipation: computationally equivalent.
    #[test]
    fn gh5_sixth_order_bit_for_bit() {
        if !gpu_available() {
            println!("GH5 skipped: no GPU device");
            return;
        }
        let p = GhParams {
            gamma0: 1.0,
            ..GhParams::default()
        };
        let check = |label: &str, mut cpu: GhGrid, dt: f64, eps_ko: f64| {
            cpu.set_sixth_order(true).unwrap();
            let mut gpu = GpuGhGrid::new(&cpu, &p, eps_ko).unwrap();
            let rates = cpu.rhs(&p, eps_ko);
            assert!(rates.iter().filter(|v| **v != 0.0).count() > 100);
            same(&format!("GH5 rhs, {label}"), &rates, &gpu.rhs().unwrap());
            for _ in 0..4 {
                cpu.step_rk4(dt, &p, eps_ko);
                gpu.step(dt).unwrap();
            }
            let mut back = cpu.clone();
            gpu.download(&mut back).unwrap();
            same(&format!("GH5 state, {label}"), cpu.raw(), back.raw());
        };
        let wave = initial_grid(GhTestbed::GaugeWave { amplitude: 0.1 }, 1);
        check("wave", wave, 0.25 / 50.0, 0.1);
        // (every mixed difference, across the periodic edges)
        let mut waves = GhGrid::new_box([9, 10, 11], 0.1);
        waves.fill_with(|x, u| {
            for (f, u) in u.iter_mut().enumerate() {
                let phase = [7.0, 6.3, 5.7].iter().zip(x).map(|(k, x)| k * x).sum::<f64>();
                *u = GhGrid::flat(f) + 0.02 * (phase + f as f64).sin();
            }
        });
        waves.set_shift_term(true);
        check("waves in every direction", waves, 0.02, 0.3);
        let ks = KerrSchild {
            mass: 1.0,
            spin: 0.0,
            position: [0.03, 0.02, 0.01],
            velocity: [0.0; 3],
        };
        for (shift_term, eps_ko) in [(true, 0.5), (true, 0.0), (false, 0.5), (false, 0.0)] {
            let mut hole = GhGrid::new(41, 0.12, GhBoundary::Fixed, [0.0; 3]);
            hole.fill(|x| data::fields(&ks, 0.0, x));
            hole.set_shift_term(shift_term);
            hole.set_excision(Some(Excision::sphere(ks.position, 1.2)))
                .unwrap();
            let label = format!("hole, shift term {shift_term}, dissipation {eps_ko}");
            check(&label, hole, 0.03, eps_ko);
        }
    }

    /// GH6: a hole at rest on three boxes with differences and joins of sixth order, each alone and both, 3 coarse steps, then a move of the
    /// finer boxes and 2 more: computationally equivalent on every box.
    #[test]
    fn gh6_sixth_order_tree_bit_for_bit() {
        if !gpu_available() {
            println!("GH6 skipped: no GPU device");
            return;
        }
        let ks = KerrSchild {
            mass: 1.0,
            spin: 0.0,
            position: [0.03, 0.02, 0.01],
            velocity: [0.0; 3],
        };
        let p = GhParams {
            gamma0: 1.0,
            ..GhParams::default()
        };
        let make = |sixth: bool, join: JoinOrder| {
            let mut t = GhTree::nested(37, 0.6, 3, [0.0; 3], GhBoundary::Fixed).unwrap();
            t.fill(|x| data::fields(&ks, 0.0, x));
            t.set_copy_reach(3).unwrap();
            t.set_shift_term(true);
            t.set_sixth_order(sixth).unwrap();
            t.set_join_order(join).unwrap();
            t.set_excision(Some(Excision::sphere(ks.position, 1.0)))
                .unwrap();
            t
        };
        let mut ends: Vec<Vec<f64>> = Vec::new();
        for (sixth, join) in [
            (false, JoinOrder::Four),
            (false, JoinOrder::Six),
            (true, JoinOrder::Four),
            (true, JoinOrder::Six),
        ] {
            let (mut cpu, mut mirror) = (make(sixth, join), make(sixth, join));
            let mut gpu = GpuGhTree::new(&mirror, &p, 0.5).unwrap();
            for part in [3, 2] {
                for _ in 0..part {
                    cpu.step(0.15, &p, 0.5);
                    gpu.step(0.15).unwrap();
                }
                gpu.download(&mut mirror).unwrap();
                for l in 0..3 {
                    same(
                        &format!("GH6 level {l}, sixth {sixth}, {join:?}, after {part}"),
                        cpu.levels[l][0].grid.raw(),
                        mirror.levels[l][0].grid.raw(),
                    );
                }
                if part == 3 {
                    let to = [0.3, 0.0, 0.0];
                    assert!(cpu.follow_target(2, to).unwrap());
                    mirror.follow_target(2, to).unwrap();
                    gpu.upload(&mirror).unwrap();
                }
            }
            let end = cpu.levels[2][0].grid.raw().to_vec();
            assert!(end.iter().all(|v| v.is_finite()));
            assert!(ends.iter().all(|e| *e != end), "an option does nothing");
            ends.push(end);
        }
    }

    /// GH1: the gauge wave on the periodic channel (constraint damping on), 20 steps: the GPU is computationally equivalent
    /// to the processor (right-hand side and state).
    #[test]
    fn gh1_gauge_wave_channel_bit_for_bit() {
        if !gpu_available() {
            println!("GH1 skipped: no GPU device");
            return;
        }
        let p = GhParams {
            gamma0: 0.5,
            ..GhParams::default()
        };
        let mut cpu = initial_grid(GhTestbed::GaugeWave { amplitude: 0.1 }, 1);
        let mut gpu = GpuGhGrid::new(&cpu, &p, 0.1).unwrap();
        same("GH1 rhs", &cpu.rhs(&p, 0.1), &gpu.rhs().unwrap());
        let dt = 0.25 / 50.0;
        for _ in 0..20 {
            cpu.step_rk4(dt, &p, 0.1);
            gpu.step(dt).unwrap();
        }
        let mut back = cpu.clone();
        gpu.download(&mut back).unwrap();
        same("GH1 state", cpu.raw(), back.raw());
    }

    /// GH2: a boosted, spinning Kerr–Schild black hole on a radiative cube with excision (one-sided stencils, and
    /// simple excision), constraint damping, the damped-wave gauge (the logarithm) and an advected source, 6 steps:
    /// computationally equivalent.
    #[test]
    fn gh2_excised_black_hole_bit_for_bit() {
        if !gpu_available() {
            println!("GH2 skipped: no GPU device");
            return;
        }
        let ks = KerrSchild {
            mass: 1.0,
            spin: 0.5,
            position: [0.0; 3],
            velocity: [0.1, 0.05, 0.0],
        };
        let p = GhParams {
            gamma0: 1.0,
            mu_l: 0.2,
            mu_s: 0.3,
            exponent: 0.5,
            velocity: ks.velocity,
        };
        for copy in [false, true] {
            let mut cpu = GhGrid::new(25, 0.3, GhBoundary::Radiative, [0.0; 3]);
            cpu.fill(|x| data::fields(&ks, 0.0, x));
            cpu.set_copy_rhs(copy).unwrap();
            cpu.set_excision(Some(Excision::sphere([0.0; 3], 1.2)))
                .unwrap();
            let mut gpu = GpuGhGrid::new(&cpu, &p, 0.2).unwrap();
            same("GH2 rhs", &cpu.rhs(&p, 0.2), &gpu.rhs().unwrap());
            for _ in 0..6 {
                cpu.step_rk4(0.075, &p, 0.2);
                gpu.step(0.075).unwrap();
            }
            let mut back = cpu.clone();
            gpu.download(&mut back).unwrap();
            same(
                if copy {
                    "GH2 state, simple excision"
                } else {
                    "GH2 state, one-sided"
                },
                cpu.raw(),
                back.raw(),
            );
        }
    }

    /// GH3: a refinement tree (three levels, the finest following nothing; excision on all) with a Schwarzschild
    /// black hole, 3 coarse steps (bands from the parents, quadratic in time after the first, restriction):
    /// computationally equivalent on every box.
    #[test]
    fn gh3_tree_bit_for_bit() {
        if !gpu_available() {
            println!("GH3 skipped: no GPU device");
            return;
        }
        let ks = KerrSchild {
            mass: 1.0,
            spin: 0.0,
            position: [0.05, 0.0, 0.0],
            velocity: [0.1, 0.0, 0.0],
        };
        let p = GhParams {
            gamma0: 0.5,
            velocity: ks.velocity,
            ..GhParams::default()
        };
        let make = || {
            let mut t = GhTree::nested(33, 0.8, 3, [0.0; 3], GhBoundary::Radiative).unwrap();
            t.fill(|x| data::fields(&ks, 0.0, x));
            t.set_excision(Some(Excision::sphere(ks.position, 1.3)))
                .unwrap();
            t
        };
        let (mut cpu, mut mirror) = (make(), make());
        let mut gpu = GpuGhTree::new(&mirror, &p, 0.1).unwrap();
        for _ in 0..3 {
            cpu.step(0.2, &p, 0.1);
            gpu.step(0.2).unwrap();
        }
        // the fine boxes move (on the host, as a run does: download, move, upload), then two more steps
        cpu.follow_target(1, [0.4, 0.0, 0.0]).unwrap();
        gpu.download(&mut mirror).unwrap();
        mirror.follow_target(1, [0.4, 0.0, 0.0]).unwrap();
        gpu.upload(&mirror).unwrap();
        for _ in 0..2 {
            cpu.step(0.2, &p, 0.1);
            gpu.step(0.2).unwrap();
        }
        gpu.download(&mut mirror).unwrap();
        for l in 0..3 {
            same(
                &format!("GH3 level {l}"),
                cpu.levels[l][0].grid.raw(),
                mirror.levels[l][0].grid.raw(),
            );
            assert_eq!(
                cpu.levels[l][0].grid.origin,
                mirror.levels[l][0].grid.origin
            );
        }
    }

    /// GH4: GH2's hole and GH3's tree with the shift term and a copy reach of 3: computationally equivalent.
    #[test]
    fn gh4_shift_term_bit_for_bit() {
        if !gpu_available() {
            println!("GH4 skipped: no GPU device");
            return;
        }
        let ks = KerrSchild {
            mass: 1.0,
            spin: 0.5,
            position: [0.0; 3],
            velocity: [0.1, 0.05, 0.0],
        };
        let p = GhParams {
            gamma0: 1.0,
            mu_l: 0.2,
            mu_s: 0.3,
            exponent: 0.5,
            velocity: ks.velocity,
        };
        let make = || {
            let mut t = GhTree::nested(33, 0.8, 3, [0.0; 3], GhBoundary::Radiative).unwrap();
            t.fill(|x| data::fields(&ks, 0.0, x));
            t.set_copy_reach(3).unwrap();
            t.set_shift_term(true);
            t.set_excision(Some(Excision::sphere([0.0; 3], 1.2)))
                .unwrap();
            t
        };
        let (mut cpu, mut back, mut off) = (make(), make(), make());
        off.set_shift_term(false);
        let mut gpu = GpuGhTree::new(&cpu, &p, 0.3).unwrap();
        for _ in 0..3 {
            cpu.step(0.2, &p, 0.3);
            off.step(0.2, &p, 0.3);
            gpu.step(0.2).unwrap();
        }
        gpu.download(&mut back).unwrap();
        for l in 0..3 {
            same(
                &format!("GH4 level {l}"),
                cpu.levels[l][0].grid.raw(),
                back.levels[l][0].grid.raw(),
            );
        }
        assert!(
            cpu.levels[2][0].grid.raw() != off.levels[2][0].grid.raw(),
            "the term does nothing"
        );
    }

    /// A grid whose kernels have the printed equations; `amd`: with the text that AMD's compiler is given.
    fn printed(g: &GhGrid, p: &GhParams, eps_ko: f64, amd: bool) -> GpuGhGrid {
        let src = printed_source(p);
        let src = if amd {
            format!("#define IN_PIECES\n{src}")
        } else {
            src
        };
        GpuGhGrid::with_source(
            g,
            &Source {
                src: &src,
                ..Source::gh(p, eps_ko, g.shift_term(), Orders::default())
            },
        )
        .unwrap()
    }

    /// The gauges, whose texts are different ones, and numbers.
    fn gauges() -> [(&'static str, GhParams); 4] {
        let p = GhParams {
            gamma0: 0.9,
            velocity: [0.3, -0.2, 0.1],
            ..GhParams::default()
        };
        [
            ("harmonic", p),
            ("shift", GhParams { mu_s: 0.7, ..p }),
            (
                "logarithm",
                GhParams {
                    mu_l: 0.4,
                    exponent: 0.3,
                    ..p
                },
            ),
            (
                "both",
                GhParams {
                    gamma0: 1.3,
                    mu_l: 0.4,
                    mu_s: 0.7,
                    ..p
                },
            ),
        ]
    }

    /// Fields without any smoothness round flat space; `far`: with numbers of 10^−310 to 10^290, a lapse² below zero, a metric without an inverse and zeros of
    /// either sign.
    fn fill(g: &mut GhGrid, far: bool) {
        let mut x = 0x2545_f491_4f6c_dd1du64;
        let mut r = move || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            (x >> 11) as f64 / (1u64 << 53) as f64
        };
        let third = g.npts() / 3;
        for (i, u) in g.raw_mut().chunks_mut(NF).enumerate() {
            u.iter_mut()
                .enumerate()
                .for_each(|(f, v)| *v = GhGrid::flat(f) + 0.2 * r() - 0.1);
            if far {
                match (r() * 200.0) as usize {
                    0 => u[0] = 0.3 * r(),
                    1 => u[4] = -r(),
                    2 => u[4..10].fill(0.0),
                    3..8 => {
                        u[(r() * NF as f64) as usize] *=
                            [1e-290, 1e-310, 1e200, 1e290][(r() * 4.0) as usize]
                    }
                    _ => {}
                }
                if i < third {
                    u[1..4].copy_from_slice(&[0.0, -0.0, 0.0]);
                    u[15] = -0.0;
                }
            }
        }
    }

    /// The printed equations give the processor's bits, in both texts (O2 of rebuild_equations_others.md).
    #[test]
    fn printed_harmonic_equations_give_the_bits_of_the_processor() {
        if !gpu_available() {
            println!("skipped: no GPU device");
            return;
        }
        let (mut differ, mut all, mut finite) = (0, 0, 0);
        for far in [false, true] {
            for (name, p) in gauges() {
                let f = roemer_core::spacetime::card::harmonic_function(&p);
                println!(
                    "{name}: {} operations at a point, at most {} numbers at a time, {} lines",
                    f.operations,
                    f.alive,
                    f.source.lines().count()
                );
                // (NVIDIA's compiler is not given the other text: its pieces are written for AMD's)
                let texts: &[bool] = if cfg!(any(feature = "hip", feature = "emulate")) {
                    &[false, true]
                } else {
                    &[false]
                };
                for &amd in texts {
                    for cut in [false, true] {
                        let mut g = GhGrid::new(
                            if cut { 25 } else { 17 },
                            0.2,
                            GhBoundary::Radiative,
                            [0.0; 3],
                        );
                        fill(&mut g, far);
                        if cut {
                            g.set_copy_reach(3).unwrap();
                            g.set_shift_term(true);
                            g.set_excision(Some(Excision::sphere([0.1, 0.0, -0.05], 0.75)))
                                .unwrap();
                        }
                        let (a, b) = (g.rhs(&p, 0.1), printed(&g, &p, 0.1, amd).rhs().unwrap());
                        let d = a
                            .iter()
                            .zip(&b)
                            .filter(|(a, b)| {
                                a.to_bits() != b.to_bits() && !(a.is_nan() && b.is_nan())
                            })
                            .count();
                        assert_eq!(d, 0, "{name}, far {far}, AMD's text {amd}, excision {cut}");
                        differ += d;
                        all += a.len();
                        finite += a.iter().filter(|a| a.is_finite() && **a != 0.0).count();
                    }
                }
            }
        }
        println!("{differ} of {all} values differ ({finite} finite and not zero)");
        assert!(finite > 500_000);
    }

    /// On a real card: the time of a step with the equations by hand and printed, in turns, and of the compilation (criteria O5 and O6 of
    /// rebuild_equations_others.md).
    #[test]
    #[ignore = "a measurement on a real card, some minutes"]
    fn harmonic_speed() {
        let sizes: &[usize] = if cfg!(feature = "emulate") {
            &[33]
        } else {
            &[65, 129]
        };
        for (name, p) in [gauges()[0], gauges()[3]] {
            for n in sizes.iter().copied() {
                let mut g = GhGrid::new(n, 0.37, GhBoundary::Radiative, [0.0; 3]);
                g.fill_with(|x, u| {
                    u.iter_mut().enumerate().for_each(|(f, u)| {
                        *u = GhGrid::flat(f)
                            + 1e-3 * ((x[0] + 2.0 * x[1] - x[2]) * (f + 3) as f64 * 0.1).sin()
                    })
                });
                // (the compilation alone, before anything else asks for these programs)
                let gpu = Gpu::new().unwrap();
                let src = printed_source(&p);
                let compile = [GH_SRC, &src].map(|src| {
                    let start = std::time::Instant::now();
                    kernels(
                        &gpu,
                        &Source {
                            src,
                            ..Source::gh(&p, 0.1, false, Orders::default())
                        },
                    )
                    .unwrap();
                    start.elapsed().as_secs_f64()
                });
                let mut cards = [
                    GpuGhGrid::new(&g, &p, 0.1).unwrap(),
                    printed(&g, &p, 0.1, false),
                ];
                let steps = |card: &mut GpuGhGrid, count: usize| {
                    let start = std::time::Instant::now();
                    (0..count).for_each(|_| card.step(1e-9).unwrap());
                    card.gpu.stream.synchronize().unwrap();
                    start.elapsed().as_secs_f64() / count as f64
                };
                cards.iter_mut().for_each(|c| {
                    steps(c, 1);
                });
                let bits = cards.each_ref().map(|c| {
                    let mut back = g.clone();
                    c.download(&mut back).unwrap();
                    back
                });
                let differ = bits[0]
                    .raw()
                    .iter()
                    .zip(bits[1].raw())
                    .filter(|(a, b)| a.to_bits() != b.to_bits())
                    .count();
                let mut times = [vec![], vec![]];
                for turn in 0..20 {
                    let one = steps(&mut cards[turn % 2], 2);
                    times[turn % 2].push(steps(
                        &mut cards[turn % 2],
                        ((0.3 / one) as usize).clamp(1, 2000),
                    ));
                }
                let [hand, new] = times.map(|mut t| {
                    t.sort_by(f64::total_cmp);
                    t[t.len() / 2] / (n * n * n) as f64 * 1e9
                });
                println!(
                    "{name} {n}³: by hand {hand:.3} ns, printed {new:.3} ns a point and step: ratio {:.3}; compiled in {:.2} s, {:.2} s: ratio {:.2}; {differ} of {} values differ",
                    hand / new,
                    compile[0],
                    compile[1],
                    compile[1] / compile[0],
                    g.raw().len()
                );
            }
        }
    }
}
