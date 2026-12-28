//! The boxes of Z4c, CCZ4 and BSSN (with any matter that lives in the same grid) for [`super::execute`].

use super::{BoxId, Boxes, Interval};
use crate::mesh::join::JoinOrder;
use crate::mesh::place::{offset, Cells};
use crate::mesh::refinement::Refined;
use crate::spacetime::z4c::Z4cParams;
use crate::spacetime::z4c_grid::Z4cGrid;

/// One box: its grid, its centre (also in whole cells), and where its parent's earlier values are kept.
pub(crate) struct Z4cBox<'a> {
    pub grid: &'a mut Z4cGrid,
    pub origin: [f64; 3],
    pub cells: Cells,
    pub parent: usize,
    pub older: &'a mut Option<Vec<f64>>,
}

/// The boxes of every level, with what the equations need.
pub(crate) struct Z4cBoxes<'a> {
    pub levels: Vec<Vec<Z4cBox<'a>>>,
    pub join: JoinOrder,
    pub params: &'a Z4cParams,
    pub eps_ko: f64,
}

impl<'a> Z4cBoxes<'a> {
    pub fn parents(&self) -> Vec<Vec<usize>> {
        self.levels.iter().map(|l| l.iter().map(|b| b.parent).collect()).collect()
    }

    /// The box, its parent, and the offset of its centre from the parent's.
    fn with_parent(&mut self, b: BoxId) -> (&mut Z4cBox<'a>, &mut Z4cGrid, [f64; 3]) {
        let (up, down) = self.levels.split_at_mut(b.level);
        let child = &mut down[0][b.index];
        let parent = &mut up[b.level - 1][child.parent];
        let offset = std::array::from_fn(|a| child.origin[a] - parent.origin[a]);
        (child, parent.grid, offset)
    }
}

impl Boxes for Z4cBoxes<'_> {
    fn values(&mut self, b: BoxId) -> &mut [f64] {
        self.levels[b.level][b.index].grid.raw_mut()
    }
    fn rates(&self, b: BoxId) -> Vec<f64> {
        self.levels[b.level][b.index].grid.rhs(self.params, self.eps_ko)
    }
    fn finish(&mut self, b: BoxId) {
        self.levels[b.level][b.index].grid.end_step(self.params);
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
        Refined::restrict(parent.grid, child.grid, offset(child.cells, parent.cells));
    }
}
