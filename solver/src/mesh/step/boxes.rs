//! Refinement boxes that hold any [`BoxGrid`], for [`super::execute`].

use super::{execute, BoxId, Boxes, Interval, Plan};
use crate::mesh::grid::{BoxGrid, Equations};
use crate::mesh::join::{Edges, JoinOrder};
use crate::mesh::nested::Refined;
use crate::mesh::place::{offset, Cells};

/// One box: its grid, its centre (also in whole cells), and where its parent's earlier values are kept.
pub(crate) struct GridBox<'a, G> {
    pub grid: &'a mut G,
    pub origin: [f64; 3],
    pub cells: Cells,
    pub parent: usize,
    pub older: &'a mut Option<Vec<f64>>,
}

/// The boxes of every level, with the equations.
pub(crate) struct GridBoxes<'a, G, E> {
    pub levels: Vec<Vec<GridBox<'a, G>>>,
    pub join: JoinOrder,
    pub edges: Edges,
    pub equations: &'a E,
}

/// One step of a grid that has no finer boxes.
pub(crate) fn step_one<G: BoxGrid>(grid: &mut G, dt: f64, equations: &impl Equations<G>) {
    let one = GridBox { grid, origin: [0.0; 3], cells: [0; 3], parent: 0, older: &mut None };
    execute(Plan::one_box(), dt, &mut GridBoxes { levels: vec![vec![one]], join: JoinOrder::Four, edges: Edges::default(), equations });
}

impl<'a, G, E> GridBoxes<'a, G, E> {
    pub fn parents(&self) -> Vec<Vec<usize>> {
        self.levels.iter().map(|l| l.iter().map(|b| b.parent).collect()).collect()
    }

    /// The box, its parent, and the offset of its centre from the parent's.
    fn with_parent(&mut self, b: BoxId) -> (&mut GridBox<'a, G>, &mut G, [f64; 3]) {
        let (up, down) = self.levels.split_at_mut(b.level);
        let child = &mut down[0][b.index];
        let parent = &mut up[b.level - 1][child.parent];
        let offset = std::array::from_fn(|a| child.origin[a] - parent.origin[a]);
        (child, parent.grid, offset)
    }
}

impl<G: BoxGrid, E: Equations<G>> Boxes for GridBoxes<'_, G, E> {
    fn values(&mut self, b: BoxId) -> &mut [f64] {
        self.levels[b.level][b.index].grid.raw_mut()
    }
    fn rates(&self, b: BoxId) -> Vec<f64> {
        self.equations.rates(self.levels[b.level][b.index].grid)
    }
    fn edge(&mut self, at: f64) {
        self.equations.edge(self.levels[0][0].grid, at);
    }
    fn finish(&mut self, b: BoxId) {
        self.equations.finish(self.levels[b.level][b.index].grid);
    }
    fn band(&mut self, b: BoxId, values: Interval, at: f64) {
        let join = self.join;
        let (child, parent, offset) = self.with_parent(b);
        Refined::fill_band(child.grid, parent.n(), parent.h(), offset, values.before, values.after, child.older.as_deref(), at, join);
    }
    fn hand(&mut self, b: BoxId, earlier: Vec<f64>) {
        *self.levels[b.level][b.index].older = Some(earlier);
    }
    fn inject(&mut self, b: BoxId) {
        let (up, down) = self.levels.split_at_mut(b.level);
        let child = &down[0][b.index];
        let parent = &mut up[b.level - 1][child.parent];
        Refined::restrict(parent.grid, child.grid, offset(child.cells, parent.cells), self.edges.copied_from());
    }
    fn refill(&mut self, b: BoxId) {
        let join = self.join;
        let (child, parent, offset) = self.with_parent(b);
        let now = parent.raw();
        Refined::fill_band(child.grid, parent.n(), parent.h(), offset, now, now, None, 1.0, join);
    }
}
