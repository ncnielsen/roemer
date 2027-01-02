//! Adaptive refinement with tags set by users and matter models: the boxes of the
//! levels `from`.. are rebuilt from an error indicator and from tags, every few coarse steps.
//!
//! **Indicator.** On every box of level l − 1 the undivided centred difference of one field, the largest over
//! the three axes: |u(i+1) − u(i−1)|/2 (`*_gradient`, i.e. h|∂u|) or |u(i+1) − 2u(i) + u(i−1)| (`*_second`, h²|∂²u|,
//! the leading term of the interpolation error and a proxy for the truncation error of a smooth field). The
//! field is χ (black holes: χ falls from 1 to 0 within about a mass of a puncture, whatever the slicing) or the
//! lapse (gauge pulses; black holes with 1+log slicing). Undivided differences scale with the spacing, so one
//! threshold gives nested regions: a finer level is wanted where the parent's cell is too coarse for the
//! feature, and less of each finer level qualifies. A point of level l − 1 whose indicator exceeds `threshold`
//! is *tagged*: level l must cover it. A Richardson estimate (a step of the parent compared with the
//! restricted child) would measure the truncation error directly but costs an extra step per level; the
//! difference indicators need only the current fields, the same on the processor and the GPU.
//!
//! **Tags from users and matter models.** A [`RefinementTagger`] (a closure `(level, x, h) → bool` is one) tags
//! points too; [`PunctureTags`] tags a cube around each puncture (the boxes of `chains_from` again, regridded),
//! [`crate::hydro::fluid3d::Tov::surface_tags`] a star's surface.
//!
//! **Clustering.** The tags of a level are clustered into rectangles of the parent's lattice by the algorithm
//! of Berger and Rigoutsos (IEEE Trans. Syst. Man Cybern. 21, 1278, 1991): a rectangle is accepted when at
//! least `efficiency` of its cells are tagged (and no side exceeds `max_box`), else it is cut at a hole of the
//! tag signatures, else at the strongest inflection of their second difference, else in the middle of its
//! longest side. Each rectangle grows by `buffer` parent cells and becomes the smallest cube around it (the
//! boxes of [`RefinedTree`] are cubes) with its centre on a parent point and at least `min_box` points per side;
//! overlapping cubes merge into their covering cube, and while a level has more than `max_boxes` boxes the
//! pair whose covering cube is smallest merges.
//!
//! **Nesting.** The levels are built finest first: every box of level l + 1, widened by the four parent cells
//! the interpolation stencils need, must lie in one box of level l; a level is widened (or a covering box added
//! and merged) until it does. Then, coarsest first, each box gets its parent; a box that does not fit the
//! fixed levels above `from` is clipped into the parent that holds its centre.
//!
//! **Filling.** A new box takes the values of the old boxes of its level where they cover it (computationally
//! equivalent, identical to the last bit) and is prolongated from its new parent elsewhere (the 4th-order Lagrange
//! interpolation of following and merging). A box that is unchanged keeps its fields and time history; a box whose
//! parent changed starts again with linear time interpolation (as after a merge). A level whose criterion and taggers
//! tag nothing keeps its boxes (each level always holds at least one box). A regrid that changes nothing leaves the
//! tree untouched.
#![allow(clippy::needless_range_loop)] // index loops over axes and levels read as the formulas do

use super::{Node, RefinedTree};
use crate::mesh::grid::BoxGrid;

/// What [`RefinedTree::plan_regrid`] returns: per level from `from` on, the cubes in the parent's lattice with
/// their parent's index; and how many boxes were clipped.
pub type RegridPlan = (Vec<Vec<(Cube, usize)>>, usize);

/// The error indicator. Which field of a grid it looks at says [`BoxGrid::criterion_field`]; a grid without that field is refused by
/// [`RefinedTree::regrid`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RefineCriterion {
    /// None: only the taggers' tags.
    None,
    /// h|∂χ|: undivided centred first differences of χ.
    ChiGradient,
    /// h|∂α|.
    LapseGradient,
    /// h²|∂²χ|: undivided second differences.
    ChiSecond,
    /// h²|∂²α|.
    LapseSecond,
}

impl RefineCriterion {
    /// From the run-file name: "chi_gradient", "lapse_gradient", "chi_second", "lapse_second", "none".
    pub fn parse(s: &str) -> Result<Self, String> {
        Ok(match s {
            "chi_gradient" => Self::ChiGradient,
            "lapse_gradient" => Self::LapseGradient,
            "chi_second" => Self::ChiSecond,
            "lapse_second" => Self::LapseSecond,
            "none" => Self::None,
            _ => return Err(format!("criterion '{s}': chi_gradient, lapse_gradient, chi_second, lapse_second or none")),
        })
    }

    /// Whether it looks at second differences, not at first ones.
    fn second(self) -> bool {
        matches!(self, Self::ChiSecond | Self::LapseSecond)
    }
}

/// Tags set by a user or a matter model.
pub trait RefinementTagger: Send + Sync {
    /// Whether the point `x` (global coordinates) of a box of level `level` (spacing `h`) needs the next finer
    /// level over it.
    fn tag(&self, level: usize, x: [f64; 3], h: f64) -> bool;
}

impl<F: Fn(usize, [f64; 3], f64) -> bool + Send + Sync> RefinementTagger for F {
    fn tag(&self, level: usize, x: [f64; 3], h: f64) -> bool {
        self(level, x, h)
    }
}

/// Every puncture asks for a box of `points` per side (at the finer level's spacing) around it on every level
/// regridded: the neighbourhood the chains of boxes (`chains_from`, `chain_points`) give it.
#[derive(Clone, Debug)]
pub struct PunctureTags {
    pub positions: Vec<[f64; 3]>,
    pub points: usize,
}

impl RefinementTagger for PunctureTags {
    fn tag(&self, _level: usize, x: [f64; 3], h: f64) -> bool {
        // the finer level's half-width (points − 1)/2 · h/2
        let half = (self.points - 1) as f64 / 4.0 * h + 1e-9 * h;
        self.positions.iter().any(|p| (0..3).all(|a| (x[a] - p[a]).abs() <= half))
    }
}

/// Several taggers: a point is tagged when any of them tags it.
pub struct AnyTagger<'a>(pub Vec<&'a dyn RefinementTagger>);

impl RefinementTagger for AnyTagger<'_> {
    fn tag(&self, level: usize, x: [f64; 3], h: f64) -> bool {
        self.0.iter().any(|t| t.tag(level, x, h))
    }
}

/// How the tree is regridded ([`RefinedTree::regrid`]).
#[derive(Clone, Debug, PartialEq)]
pub struct RegridSettings {
    /// The coarsest level rebuilt (≥ 1); the levels above stay as they are.
    pub from: usize,
    pub criterion: RefineCriterion,
    /// A point is tagged when its indicator exceeds this.
    pub threshold: f64,
    /// Parent cells added around every cluster (room for features to move between regrids).
    pub buffer: usize,
    /// Fewest points per side of a box (≡ 1 mod 4, ≥ 9).
    pub min_box: usize,
    /// Most points per side a cluster may have before it is cut (0: no limit); boxes that merge because they
    /// overlap may exceed it.
    pub max_box: usize,
    /// Most boxes per level.
    pub max_boxes: usize,
    /// Berger–Rigoutsos: the least fraction of tagged cells a rectangle needs to be accepted.
    pub efficiency: f64,
}

impl Default for RegridSettings {
    fn default() -> Self {
        Self { from: 1, criterion: RefineCriterion::ChiGradient, threshold: 0.05, buffer: 2, min_box: 9, max_box: 0, max_boxes: 8, efficiency: 0.7 }
    }
}

/// An inclusive rectangle of lattice points.
pub type Rect = ([i64; 3], [i64; 3]);

/// Berger–Rigoutsos clustering of the lattice points `tags` into rectangles that hold them all: each accepted
/// rectangle has at least `efficiency` of its points tagged and no side longer than `max_width` points (0: no
/// limit), unless a cut would leave a side shorter than `min_width` points.
pub fn cluster(tags: &[[i64; 3]], efficiency: f64, min_width: i64, max_width: i64) -> Vec<Rect> {
    let mut out = Vec::new();
    let mut sorted = tags.to_vec();
    sorted.sort_unstable();
    sorted.dedup();
    split(sorted, efficiency, min_width.max(1), max_width, &mut out);
    out
}

fn bounds(tags: &[[i64; 3]]) -> Rect {
    let mut lo = [i64::MAX; 3];
    let mut hi = [i64::MIN; 3];
    for t in tags {
        for a in 0..3 {
            lo[a] = lo[a].min(t[a]);
            hi[a] = hi[a].max(t[a]);
        }
    }
    (lo, hi)
}

fn split(tags: Vec<[i64; 3]>, eff: f64, minw: i64, maxw: i64, out: &mut Vec<Rect>) {
    if tags.is_empty() {
        return;
    }
    let (lo, hi) = bounds(&tags);
    let size: [i64; 3] = std::array::from_fn(|a| hi[a] - lo[a] + 1);
    let volume = size.iter().product::<i64>() as f64;
    let too_big = maxw > 0 && size.iter().any(|&s| s > maxw);
    if !too_big && tags.len() as f64 >= eff * volume {
        out.push((lo, hi));
        return;
    }
    // a cut after position `c` (relative) of axis `a` is allowed when both sides keep min_width points
    let allowed = |a: usize, c: i64| c + 1 >= minw && size[a] - c > minw;
    let sig: Vec<Vec<i64>> = (0..3)
        .map(|a| {
            let mut s = vec![0i64; size[a] as usize];
            for t in &tags {
                s[(t[a] - lo[a]) as usize] += 1;
            }
            s
        })
        .collect();
    // distance of a cut from the middle, for ties
    let off = |a: usize, c: i64| (2 * c + 1 - size[a]).abs();
    let mut cut: Option<(usize, i64)> = None;
    // 1. a hole (a plane without tags): cut beside the one nearest the middle
    let mut best = i64::MAX;
    for a in 0..3 {
        for (i, &v) in sig[a].iter().enumerate() {
            let i = i as i64;
            if v == 0 {
                for c in [i - 1, i] {
                    if c >= 0 && c < size[a] - 1 && allowed(a, c) && off(a, c) < best {
                        best = off(a, c);
                        cut = Some((a, c));
                    }
                }
            }
        }
    }
    // 2. the strongest sign change of the signature's second difference (an edge of a cluster)
    if cut.is_none() {
        let mut strongest = (0i64, i64::MAX);
        for a in 0..3 {
            let s = &sig[a];
            let n = s.len();
            if n < 4 {
                continue;
            }
            let lap: Vec<i64> = (1..n - 1).map(|i| s[i - 1] - 2 * s[i] + s[i + 1]).collect();
            for j in 0..lap.len() - 1 {
                if (lap[j] < 0 && lap[j + 1] > 0) || (lap[j] > 0 && lap[j + 1] < 0) {
                    // lap[j] belongs to point j + 1; cut between points j + 1 and j + 2
                    let c = j as i64 + 1;
                    let strength = (lap[j + 1] - lap[j]).abs();
                    if allowed(a, c) && (strength > strongest.0 || (strength == strongest.0 && off(a, c) < strongest.1)) {
                        strongest = (strength, off(a, c));
                        cut = Some((a, c));
                    }
                }
            }
        }
    }
    // 3. the middle of the longest side
    if cut.is_none() {
        let a = (0..3).max_by_key(|&a| (size[a], -(a as i64))).unwrap();
        let c = size[a] / 2 - 1;
        if allowed(a, c) {
            cut = Some((a, c));
        }
    }
    match cut {
        None => out.push((lo, hi)),
        Some((a, c)) => {
            let at = lo[a] + c;
            let (left, right): (Vec<_>, Vec<_>) = tags.into_iter().partition(|t| t[a] <= at);
            split(left, eff, minw, maxw, out);
            split(right, eff, minw, maxw, out);
        }
    }
}

/// A cubic box in its parent's lattice: centre `c` (a parent point), half-width `k` parent cells (4k + 1
/// points of its own spacing per side).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Cube {
    pub c: [i64; 3],
    pub k: i64,
}

impl Cube {
    /// The smallest cube (half-width at least `kmin`) holding the rectangle.
    pub fn around(r: Rect, kmin: i64) -> Self {
        let (lo, hi) = r;
        let c: [i64; 3] = std::array::from_fn(|a| (lo[a] + hi[a]).div_euclid(2));
        let k = (0..3).map(|a| (hi[a] - c[a]).max(c[a] - lo[a])).max().unwrap().max(kmin);
        Self { c, k }
    }
    pub fn rect(&self) -> Rect {
        (self.c.map(|v| v - self.k), self.c.map(|v| v + self.k))
    }
    /// The closed cubes overlap (as the tree's boxes are tested).
    pub fn overlaps(&self, o: &Cube) -> bool {
        (0..3).all(|a| (self.c[a] - o.c[a]).abs() <= self.k + o.k)
    }
    fn union(&self, o: &Cube) -> Cube {
        let (a, b) = (self.rect(), o.rect());
        Cube::around((std::array::from_fn(|i| a.0[i].min(b.0[i])), std::array::from_fn(|i| a.1[i].max(b.1[i]))), 0)
    }
    fn contains_rect(&self, r: &Rect) -> bool {
        (0..3).all(|a| r.0[a] >= self.c[a] - self.k && r.1[a] <= self.c[a] + self.k)
    }
    pub fn points(&self) -> usize {
        4 * self.k as usize + 1
    }
}

/// Merge overlapping cubes into their covering cubes until none overlap.
fn merge_overlapping(cubes: &mut Vec<Cube>) {
    'again: loop {
        for a in 0..cubes.len() {
            for b in a + 1..cubes.len() {
                if cubes[a].overlaps(&cubes[b]) {
                    cubes[a] = cubes[a].union(&cubes[b]);
                    cubes.remove(b);
                    continue 'again;
                }
            }
        }
        return;
    }
}

/// The cubes of one level from its tags (clustered, grown by `buffer`), merged where they overlap and down to
/// `max_boxes`.
pub fn cubes_from_tags(tags: &[[i64; 3]], s: &RegridSettings) -> Vec<Cube> {
    let kmin = ((s.min_box.max(5) - 1) / 4) as i64;
    let maxw = if s.max_box == 0 { 0 } else { ((s.max_box - 1) / 2) as i64 + 1 };
    let b = s.buffer as i64;
    let mut cubes: Vec<Cube> = cluster(tags, s.efficiency, 2 * kmin + 1, maxw).into_iter().map(|(lo, hi)| Cube::around((lo.map(|v| v - b), hi.map(|v| v + b)), kmin)).collect();
    limit(&mut cubes, s.max_boxes);
    cubes
}

/// Merge overlaps, then the pairs with the smallest covering cube while there are more than `max_boxes`.
fn limit(cubes: &mut Vec<Cube>, max_boxes: usize) {
    merge_overlapping(cubes);
    while cubes.len() > max_boxes.max(1) {
        let mut best = (i64::MAX, 0, 1);
        for a in 0..cubes.len() {
            for b in a + 1..cubes.len() {
                let k = cubes[a].union(&cubes[b]).k;
                if k < best.0 {
                    best = (k, a, b);
                }
            }
        }
        let (_, a, b) = best;
        cubes[a] = cubes[a].union(&cubes[b]);
        cubes.remove(b);
        merge_overlapping(cubes);
    }
}

/// What [`RefinedTree::regrid`] did.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct RegridReport {
    /// Whether the layout changed.
    pub changed: bool,
    /// Boxes per level afterwards.
    pub boxes: Vec<usize>,
    /// Boxes clipped to fit the fixed levels (their tags not all covered).
    pub clipped: usize,
}

impl<G: BoxGrid> RefinedTree<G> {
    /// Spacing of level `l`.
    fn spacing(&self, l: usize) -> f64 {
        self.levels[l][0].grid.h()
    }

    /// `node`'s centre as an index of its level's lattice (the points c₀ + I·h_l, c₀ the coarsest centre).
    fn centre_index(&self, node: &Node<G>) -> [i64; 3] {
        // (whole cells of the level above, each two of this one's)
        node.cells.map(|c| 2 * c)
    }

    /// `node` as a cube of the lattice of the level above.
    fn cube_of(&self, node: &Node<G>) -> Cube {
        Cube { c: node.cells, k: ((node.grid.n() - 1) / 4) as i64 }
    }

    /// The points of level l − 1 that need level l over them (lattice of level l − 1): the indicator above the
    /// threshold, or a tagger's tag. Exposed for tests and diagnostics.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn tags(&self, l: usize, s: &RegridSettings, tagger: Option<&dyn RefinementTagger>) -> Vec<[i64; 3]> {
        use rayon::prelude::*;
        let c0 = self.levels[0][0].origin;
        let field = self.levels[0][0].grid.criterion_field(s.criterion).map(|f| (f, s.criterion.second()));
        let mut out = Vec::new();
        for node in &self.levels[l - 1] {
            let g = &node.grid;
            let (n, h) = (g.n(), g.h());
            let st = g.fields();
            let ci = self.centre_index(node);
            let half = ((n - 1) / 2) as i64;
            let raw = g.raw();
            let at = |i: usize, j: usize, k: usize, f: usize| raw[((i * n + j) * n + k) * st + f];
            let part: Vec<[i64; 3]> = (0..n)
                .into_par_iter()
                .flat_map_iter(|i| {
                    let mut v = Vec::new();
                    for j in 0..n {
                        for k in 0..n {
                            let gi = [ci[0] + i as i64 - half, ci[1] + j as i64 - half, ci[2] + k as i64 - half];
                            let mut tag = false;
                            if let Some((f, second)) = field
                                && (1..n - 1).contains(&i)
                                && (1..n - 1).contains(&j)
                                && (1..n - 1).contains(&k)
                            {
                                let u = at(i, j, k, f);
                                let d = |p: f64, m: f64| if second { (p - 2.0 * u + m).abs() } else { 0.5 * (p - m).abs() };
                                let e = d(at(i + 1, j, k, f), at(i - 1, j, k, f)).max(d(at(i, j + 1, k, f), at(i, j - 1, k, f))).max(d(at(i, j, k + 1, f), at(i, j, k - 1, f)));
                                tag = e > s.threshold;
                            }
                            if !tag && let Some(t) = tagger {
                                let x = [c0[0] + gi[0] as f64 * h, c0[1] + gi[1] as f64 * h, c0[2] + gi[2] as f64 * h];
                                tag = t.tag(l - 1, x, h);
                            }
                            if tag {
                                v.push(gi);
                            }
                        }
                    }
                    v
                })
                .collect();
            out.extend(part);
        }
        out
    }

    /// The boxes [`RefinedTree::regrid`] would make (per level from `s.from` on: cube in the parent's lattice and
    /// the parent's index), and how many were clipped. Reads the fields (for the indicator) but changes nothing.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn plan_regrid(&self, s: &RegridSettings, tagger: Option<&dyn RefinementTagger>) -> Result<RegridPlan, String> {
        let n_levels = self.levels.len();
        if s.from < 1 || s.from >= n_levels {
            return Err(format!("regrid: from = {} needs 1 ≤ from < levels ({n_levels})", s.from));
        }
        if s.criterion != RefineCriterion::None && self.levels[0][0].grid.criterion_field(s.criterion).is_none() {
            return Err(format!("regrid: the boxes ({}) have no field for the criterion {:?}: use none, and a tagger", self.levels[0][0].grid.model(), s.criterion));
        }
        // between a box and its parent's faces, as `fits`
        let margin = self.join.margin() as i64;
        // finest first: clusters, then widened until every finer box (with the stencils' margin) lies in one box
        let mut cubes: Vec<Vec<Cube>> = vec![Vec::new(); n_levels];
        for l in (s.from..n_levels).rev() {
            let tags = self.tags(l, s, tagger);
            let mut level: Vec<Cube> = if tags.is_empty() { self.levels[l].iter().map(|nd| self.cube_of(nd)).collect() } else { cubes_from_tags(&tags, s) };
            if l + 1 < n_levels {
                for ch in &cubes[l + 1] {
                    let r = coarsen(needed(ch, margin));
                    if !level.iter().any(|c| c.contains_rect(&r)) {
                        level.push(Cube::around(r, 0));
                    }
                }
            }
            // merging only grows boxes: what held a finer box's region still does
            limit(&mut level, s.max_boxes);
            cubes[l] = level;
        }
        // coarsest first: parents, clipping into the fixed levels
        let mut clipped = 0;
        let mut out: Vec<Vec<(Cube, usize)>> = Vec::new();
        for l in s.from..n_levels {
            // the possible parents as rectangles of level l − 1's lattice
            let parents: Vec<Rect> = if l == s.from {
                self.levels[l - 1]
                    .iter()
                    .map(|nd| {
                        let ci = self.centre_index(nd);
                        let half = ((nd.grid.n() - 1) / 2) as i64;
                        (ci.map(|v| v - half), ci.map(|v| v + half))
                    })
                    .collect()
            } else {
                out[l - s.from - 1].iter().map(|(c, _)| (c.c.map(|v| 2 * (v - c.k)), c.c.map(|v| 2 * (v + c.k)))).collect()
            };
            let parent_of = |c: &Cube| parents.iter().position(|p| inside(&needed(c, margin), p));
            let mut level = cubes[l].clone();
            let mut round = 0;
            loop {
                let mut clipped_now = false;
                for cube in level.iter_mut() {
                    if parent_of(cube).is_none() {
                        clip(cube, &parents, margin).map_err(|e| format!("regrid: level {} is too small for the boxes of level {l} ({e})", l - 1))?;
                        clipped += 1;
                        clipped_now = true;
                    }
                }
                let before = level.len();
                merge_overlapping(&mut level);
                if !clipped_now && level.len() == before {
                    break;
                }
                round += 1;
                if round > 20 {
                    return Err(format!("regrid: the boxes of level {l} cannot be fitted into level {}", l - 1));
                }
            }
            let assigned: Vec<usize> = level.iter().map(|c| parent_of(c).unwrap()).collect();
            out.push(level.into_iter().zip(assigned).collect());
        }
        Ok((out, clipped))
    }

    /// Rebuild the boxes of levels `s.from`.. from the indicator and the tags of `tagger` (see the module
    /// documentation): new boxes are filled from the old boxes where they cover them and from their parents
    /// elsewhere. Nothing changes when the layout stays the same.
    pub fn regrid(&mut self, s: &RegridSettings, tagger: Option<&dyn RefinementTagger>) -> crate::Result<RegridReport> {
        self.regrid_s(s, tagger).map_err(crate::Error::numerics)
    }

    fn regrid_s(&mut self, s: &RegridSettings, tagger: Option<&dyn RefinementTagger>) -> Result<RegridReport, String> {
        let (plan, clipped) = self.plan_regrid(s, tagger)?;
        let n_levels = self.levels.len();
        // the layout as lattice indices: (points, centre index, parent) per box, before and after
        let old: Vec<Vec<(usize, [i64; 3], usize)>> = (0..n_levels).map(|l| self.levels[l].iter().map(|nd| (nd.grid.n(), self.centre_index(nd), nd.parent)).collect()).collect();
        let new: Vec<Vec<(usize, [i64; 3], usize)>> = plan.iter().map(|lv| lv.iter().map(|(c, p)| (c.points(), c.c.map(|v| 2 * v), *p)).collect()).collect();
        let boxes = |t: &Self| t.levels.iter().map(|l| l.len()).collect::<Vec<_>>();
        if old[s.from..] == new[..] {
            return Ok(RegridReport { changed: false, boxes: boxes(self), clipped });
        }
        let (c0, join) = (self.levels[0][0].origin, self.join);
        for l in s.from..n_levels {
            let (h, hp) = (self.spacing(l), self.spacing(l - 1));
            let mut nodes: Vec<Node<G>> = Vec::new();
            for &(n, ci, parent) in &new[l - s.from] {
                // the parent: already rebuilt, or fixed
                let pnode = &self.levels[l - 1][parent];
                let pci = self.centre_index(pnode);
                if let Some(k) = old[l].iter().position(|o| o.0 == n && o.1 == ci) {
                    // an unchanged box keeps its fields, and its time history when its parent is the same box
                    let op = &old[l - 1][old[l][k].2];
                    let older = if op.0 == pnode.grid.n() && op.1 == pci { self.levels[l][k].older.clone() } else { None };
                    let kept = &self.levels[l][k];
                    nodes.push(Node::new(kept.grid.clone(), kept.origin, kept.cells, parent, older));
                    continue;
                }
                let mut g = pnode.grid.empty_box(n, h);
                g.set_prescribed_boundary(true);
                let st = g.fields();
                let half = ((n - 1) / 2) as i64;
                let (pn, praw) = (pnode.grid.n(), pnode.grid.raw());
                // the parent's centre in this level's lattice
                let pc: [i64; 3] = pci.map(|v| 2 * v);
                let olds: Vec<(&Node<G>, [i64; 3], i64)> = self.levels[l].iter().zip(&old[l]).map(|(nd, o)| (nd, o.1, ((o.0 - 1) / 2) as i64)).collect();
                let raw = g.raw_mut();
                for ix in 0..n {
                    for iy in 0..n {
                        for iz in 0..n {
                            let gi = [ci[0] + ix as i64 - half, ci[1] + iy as i64 - half, ci[2] + iz as i64 - half];
                            let b = ((ix * n + iy) * n + iz) * st;
                            let from_old = olds.iter().find_map(|(nd, oc, oh)| {
                                let idx: [i64; 3] = std::array::from_fn(|a| gi[a] - oc[a] + oh);
                                idx.iter().all(|&v| v >= 0 && v <= 2 * oh).then_some((*nd, idx))
                            });
                            match from_old {
                                Some((nd, idx)) => {
                                    let (m, [i, j, k]) = (nd.grid.n(), idx.map(|v| v as usize));
                                    let s0 = ((i * m + j) * m + k) * st;
                                    raw[b..b + st].copy_from_slice(&nd.grid.raw()[s0..s0 + st]);
                                }
                                None => {
                                    let x = [(gi[0] - pc[0]) as f64 * h, (gi[1] - pc[1]) as f64 * h, (gi[2] - pc[2]) as f64 * h];
                                    join.interpolate_all(praw, pn, hp, st, x, &mut raw[b..b + st]).ok_or_else(|| format!("regrid: point {x:?} outside its parent"))?;
                                }
                            }
                        }
                    }
                }
                let origin = [c0[0] + ci[0] as f64 * h, c0[1] + ci[1] as f64 * h, c0[2] + ci[2] as f64 * h];
                nodes.push(Node::new(g, origin, ci.map(|v| v / 2), parent, None));
            }
            self.levels[l] = nodes;
        }
        self.check_fits()?;
        Ok(RegridReport { changed: true, boxes: boxes(self), clipped })
    }
}

/// The region of the parent's lattice a box needs: itself and the stencils' `margin`.
fn needed(c: &Cube, margin: i64) -> Rect {
    (c.c.map(|v| v - c.k - margin), c.c.map(|v| v + c.k + margin))
}

/// The smallest rectangle of the next coarser lattice holding `r`.
fn coarsen(r: Rect) -> Rect {
    (r.0.map(|v| v.div_euclid(2)), r.1.map(|v| (v + 1).div_euclid(2)))
}

fn inside(r: &Rect, p: &Rect) -> bool {
    (0..3).all(|a| r.0[a] >= p.0[a] && r.1[a] <= p.1[a])
}

/// Shrink and move `cube` into the parent (rectangle of the parent's lattice) nearest its centre, `margin` cells from its faces.
fn clip(cube: &mut Cube, parents: &[Rect], margin: i64) -> Result<(), String> {
    let p = (0..parents.len())
        .min_by_key(|&p| (0..3).map(|a| (2 * cube.c[a] - (parents[p].0[a] + parents[p].1[a])).abs()).max().unwrap())
        .ok_or("no parent")?;
    let (plo, phi) = parents[p];
    let kmax = (0..3).map(|a| (phi[a] - plo[a] - 2 * margin) / 2).min().unwrap();
    if kmax < 2 {
        return Err(format!("parent {p} holds no box of 9 points inside its margins"));
    }
    cube.k = cube.k.min(kmax);
    for a in 0..3 {
        cube.c[a] = cube.c[a].clamp(plo[a] + margin + cube.k, phi[a] - margin - cube.k);
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mesh::refinement_tree::{Node, RefinedTree};
    use crate::initial_data::punctures::{brill_lindquist, InitialLapse, Puncture};
    use crate::mesh::refinement::nested_cubes;
    use crate::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
    use crate::spacetime::z4c::{Z4cParams, Z_CHI};

    fn filled(lo: [i64; 3], hi: [i64; 3]) -> Vec<[i64; 3]> {
        let mut v = Vec::new();
        for x in lo[0]..=hi[0] {
            for y in lo[1]..=hi[1] {
                for z in lo[2]..=hi[2] {
                    v.push([x, y, z]);
                }
            }
        }
        v
    }

    fn covers(rects: &[Rect], t: &[i64; 3]) -> usize {
        rects.iter().filter(|(lo, hi)| (0..3).all(|a| t[a] >= lo[a] && t[a] <= hi[a])).count()
    }

    /// Berger–Rigoutsos: two blobs are cut at the hole between them into exactly their boxes; an L is cut at its
    /// inflection into efficient pieces; a long line is cut below max_width; every tag lies in exactly one box.
    #[test]
    fn clustering_tags_into_boxes() {
        let mut tags = filled([0, 0, 0], [4, 4, 4]);
        tags.extend(filled([10, 0, 0], [14, 4, 4]));
        let r = cluster(&tags, 0.7, 1, 0);
        assert_eq!(r.len(), 2, "{r:?}");
        assert!(r.contains(&([0, 0, 0], [4, 4, 4])) && r.contains(&([10, 0, 0], [14, 4, 4])), "{r:?}");
        // an L: its bounding box is half empty
        let mut l = filled([0, 0, 0], [9, 2, 2]);
        l.extend(filled([0, 3, 0], [2, 9, 2]));
        let r = cluster(&l, 0.7, 1, 0);
        assert!(r.len() >= 2, "{r:?}");
        for (lo, hi) in &r {
            let vol: i64 = (0..3).map(|a| hi[a] - lo[a] + 1).product();
            let inside = l.iter().filter(|t| (0..3).all(|a| t[a] >= lo[a] && t[a] <= hi[a])).count() as i64;
            assert!(inside as f64 >= 0.7 * vol as f64, "{lo:?}..{hi:?}: {inside} of {vol}");
        }
        assert!(l.iter().all(|t| covers(&r, t) == 1));
        // a line of 30 cut into pieces of at most 10
        let line = filled([0, 0, 0], [29, 0, 0]);
        let r = cluster(&line, 0.7, 1, 10);
        assert!(r.iter().all(|(lo, hi)| hi[0] - lo[0] < 10) && line.iter().all(|t| covers(&r, t) == 1), "{r:?}");
        // min_width: a sparse set narrower than twice the minimum is not cut
        let sparse = vec![[0, 0, 0], [5, 0, 0]];
        assert_eq!(cluster(&sparse, 0.9, 4, 0), vec![([0, 0, 0], [5, 0, 0])]);
        // cubes: centred on a lattice point, at least min_box, overlapping ones merged, max_boxes respected
        let s = RegridSettings { buffer: 1, min_box: 13, max_boxes: 8, ..Default::default() };
        let c = cubes_from_tags(&tags, &s);
        assert_eq!(c.len(), 2);
        assert!(c.iter().all(|c| c.k >= 3 && c.points() % 4 == 1));
        let s1 = RegridSettings { max_boxes: 1, ..s.clone() };
        let one = cubes_from_tags(&tags, &s1);
        assert_eq!(one.len(), 1);
        assert!(tags.iter().all(|t| covers(&[one[0].rect()], t) == 1));
        let s2 = RegridSettings { buffer: 3, ..s };
        assert_eq!(cubes_from_tags(&tags, &s2).len(), 1, "grown by 3 cells the cubes overlap and merge");
    }

    /// The regrid's interpolation is computationally equivalent to `sphere::interpolate`.
    #[test]
    fn interpolate_all_equals_interpolate() {
        let mut g = Z4cGrid::new(13, 0.3, Z4cBoundary::Sommerfeld);
        g.fill_from_adm(|x| ([1.0 + 0.1 * x[0].sin(), 0.01 * x[1], 0.0, 1.0, 0.02 * x[2] * x[0], 1.0], [0.0; 6], 1.0 + 0.1 * (x[0] * x[1]).cos(), [0.1 * x[2], 0.0, 0.0]));
        let st = g.raw().len() / 13usize.pow(3);
        let x = [0.37, -0.81, 1.13];
        let mut out = vec![0.0; st];
        crate::mesh::join::JoinOrder::Four.interpolate_all(g.raw(), 13, 0.3, st, x, &mut out).unwrap();
        // (more fields than are summed side by side)
        let (wide, mut all) = (2 * st, vec![0.0; 2 * st]);
        let twice: Vec<f64> = g.raw().chunks(st).flat_map(|p| p.iter().chain(p).copied()).collect();
        for join in [crate::mesh::join::JoinOrder::Four, crate::mesh::join::JoinOrder::Six] {
            join.interpolate_all(&twice, 13, 0.3, wide, x, &mut all).unwrap();
            for f in 0..wide {
                assert_eq!(all[f].to_bits(), join.interpolate(g.raw(), 13, 0.3, st, f % st, x).unwrap().to_bits());
            }
        }
        for f in 0..st {
            assert_eq!(out[f].to_bits(), crate::analysis::sphere::interpolate(g.raw(), 13, 0.3, st, f, x).unwrap().to_bits());
        }
    }

    /// A tree with four levels of concentric boxes.
    fn concentric(n0: usize, n: usize, h0: f64, levels: usize) -> RefinedTree {
        let mut layout: Vec<Vec<(Z4cGrid, [f64; 3])>> = vec![vec![(Z4cGrid::new(n0, h0, Z4cBoundary::Sommerfeld), [0.0; 3])]];
        for g in nested_cubes(n, h0, levels).into_iter().skip(1) {
            layout.push(vec![(g, [0.0; 3])]);
        }
        let mut t = RefinedTree::new(layout).unwrap();
        t.levels[0][0].grid.set_radpower(Some(1.0));
        t
    }

    /// The layout's invariants: boxes of n ≡ 1 (mod 4), centred on a point of their parent, inside it with the
    /// stencils' margin, not overlapping on a level; every tag of level l covered by a box of level l.
    fn check_layout(t: &RefinedTree, tags: &[Vec<[i64; 3]>], from: usize) {
        t.check_fits().unwrap();
        assert!(t.places_agree());
        for l in 1..t.levels.len() {
            let hp = t.spacing(l - 1);
            for (i, nd) in t.levels[l].iter().enumerate() {
                assert_eq!(nd.grid.n() % 4, 1);
                let p = &t.levels[l - 1][nd.parent];
                for a in 0..3 {
                    let d = (nd.origin[a] - p.origin[a]) / hp;
                    assert!((d - d.round()).abs() < 1e-9, "level {l} box {i}: not on a parent point ({d})");
                }
                for (j, o) in t.levels[l].iter().enumerate().skip(i + 1) {
                    assert!(!crate::mesh::place::overlap(nd.cells, nd.grid.n(), o.cells, o.grid.n()), "level {l}: boxes {i} and {j} overlap");
                }
            }
            if l >= from {
                for g in &tags[l] {
                    let x: [f64; 3] = std::array::from_fn(|a| t.levels[0][0].origin[a] + g[a] as f64 * hp);
                    assert!(t.levels[l].iter().any(|nd| nd.contains(x)), "level {l}: tag {g:?} not covered");
                }
            }
        }
    }

    /// User tags (a closure) around two points: the levels are rebuilt into two chains of boxes, aligned,
    /// nested and covering every tag; values of old boxes are kept, computationally equivalent, where the new boxes
    /// cover them; a second regrid changes nothing.
    #[test]
    fn regrid_by_user_tags_builds_nested_aligned_boxes() {
        let mut t = concentric(41, 17, 0.4, 4);
        let pulse = |x: [f64; 3]| ([1.0, 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], 1.0 + 0.02 * (-(x[0] * x[0] + x[1] * x[1] + x[2] * x[2])).exp(), [0.0; 3]);
        t.fill_from_adm(pulse);
        t.step(0.1, &Z4cParams::default(), 0.1);
        let p = [[-2.13, 0.31, 0.02], [2.27, -0.11, 0.19]];
        let tagger = move |_l: usize, x: [f64; 3], _h: f64| p.iter().any(|q| (0..3).map(|a| (x[a] - q[a]).powi(2)).sum::<f64>() < 0.36);
        let s = RegridSettings { criterion: RefineCriterion::None, ..Default::default() };
        // a value of level 1 inside the old box and (surely) inside the new left box
        let probe = [-1.2, 0.0, 0.0];
        let old_level1 = &t.levels[1][0];
        let idx = |nd: &Node, x: [f64; 3]| -> usize {
            let i: Vec<usize> = (0..3).map(|a| ((x[a] - nd.origin[a]) / nd.grid.h() + (nd.grid.n() - 1) as f64 / 2.0).round() as usize).collect();
            nd.grid.index(i[0], i[1], i[2])
        };
        let before = old_level1.grid.raw()[idx(old_level1, probe)..idx(old_level1, probe) + 22].to_vec();
        let tags: Vec<Vec<[i64; 3]>> = (0..4).map(|l| if l == 0 { Vec::new() } else { t.tags(l, &s, Some(&tagger)) }).collect();
        let rep = t.regrid(&s, Some(&tagger)).unwrap();
        assert!(rep.changed && rep.clipped == 0, "{rep:?}");
        check_layout(&t, &tags, 1);
        let nd = t.levels[1].iter().find(|nd| nd.contains(probe)).unwrap();
        let after = &nd.grid.raw()[idx(nd, probe)..idx(nd, probe) + 22];
        assert!(before.iter().zip(after).all(|(a, b)| a.to_bits() == b.to_bits()), "kept values changed");
        // the tags of a level are found on the level above as it was, so a feature far from the old boxes
        // reaches the finest level after a few regrids (one level per regrid)
        let mut regrids = 1;
        loop {
            let tags: Vec<Vec<[i64; 3]>> = (0..4).map(|l| if l == 0 { Vec::new() } else { t.tags(l, &s, Some(&tagger)) }).collect();
            let rep = t.regrid(&s, Some(&tagger)).unwrap();
            check_layout(&t, &tags, 1);
            if !rep.changed {
                break;
            }
            regrids += 1;
            assert!(regrids <= 4, "{rep:?}");
        }
        let boxes: Vec<usize> = t.levels.iter().map(|l| l.len()).collect();
        assert_eq!(boxes[2..], [2, 2], "after {regrids} regrids");
        for q in p {
            assert!(t.levels[3].iter().filter(|nd| nd.contains(q)).count() == 1);
        }
        // nothing moved: the second regrid leaves everything as it is
        let snapshot: Vec<Vec<f64>> = t.levels.iter().flatten().map(|nd| nd.grid.raw().to_vec()).collect();
        let rep2 = t.regrid(&s, Some(&tagger)).unwrap();
        assert!(!rep2.changed);
        assert!(t.levels.iter().flatten().zip(&snapshot).all(|(nd, v)| nd.grid.raw().iter().zip(v).all(|(a, b)| a.to_bits() == b.to_bits())));
        // and the tree steps
        t.step(0.1, &Z4cParams::default(), 0.1);
        assert!(t.levels.iter().flatten().all(|nd| nd.grid.raw().iter().all(|v| v.is_finite())));
    }

    /// A matter model's tags (7f): a TOV star asks for its surface; the finer level covers the whole shell.
    #[test]
    fn a_star_tags_its_surface() {
        let tov = crate::hydro::fluid3d::Tov::solve(100.0, 2.0, 1.28e-3);
        let mut t = concentric(41, 25, 0.8, 2);
        t.fill_from_adm(|x| tov.at(x).0);
        let tagger = tov.surface_tags(0.8);
        let s = RegridSettings { criterion: RefineCriterion::None, ..Default::default() };
        let tags = vec![Vec::new(), t.tags(1, &s, Some(&tagger))];
        assert!(tags[1].len() > 100);
        let rep = t.regrid(&s, Some(&tagger)).unwrap();
        check_layout(&t, &tags, 1);
        println!("star of isotropic radius {:.3}: {} surface tags, {:?} boxes", tov.radius_isotropic, tags[1].len(), rep.boxes);
    }

    /// A binary (Brill–Lindquist, two punctures of mass 0.5): with the χ criterion alone the finest levels get
    /// one box around each black hole; as the holes approach (data set up again at smaller separations) the
    /// boxes merge, coarser levels first, into one around both.
    #[test]
    fn a_binary_gets_boxes_around_both_holes_that_merge() {
        let s = RegridSettings { criterion: RefineCriterion::ChiGradient, threshold: 0.02, ..Default::default() };
        let mut t = concentric(41, 17, 0.8, 4);
        let s = RegridSettings { threshold: 0.05, ..s };
        let mut history = Vec::new();
        for d in [3.0, 2.0, 1.4, 1.0, 0.7, 0.4] {
            let p = [[d + 0.013, 0.021, 0.017], [-d + 0.013, 0.021, 0.017]];
            let data = || brill_lindquist(p.iter().map(|&position| Puncture { mass: 0.5, position }).collect(), InitialLapse::PreCollapsed);
            t.fill_from_adm(data());
            for _ in 0..4 {
                let tags: Vec<Vec<[i64; 3]>> = (0..t.levels.len()).map(|l| if l == 0 { Vec::new() } else { t.tags(l, &s, None) }).collect();
                let rep = t.regrid(&s, None).unwrap();
                check_layout(&t, &tags, 1);
                t.fill_from_adm(data());
                if !rep.changed {
                    break;
                }
            }
            let boxes: Vec<usize> = t.levels.iter().map(|l| l.len()).collect();
            let finest = t.levels.len() - 1;
            for q in p {
                assert!(t.levels[finest].iter().any(|nd| nd.contains(q)), "d = {d}: puncture {q:?} not in a finest box");
            }
            println!("d = {d}: boxes per level {boxes:?}, finest half-widths {:?}", t.levels[finest].iter().map(|nd| nd.half_width()).collect::<Vec<_>>());
            history.push(boxes);
        }
        let finest = history[0].len() - 1;
        assert_eq!(history[0][finest], 2, "{history:?}");
        assert_eq!(history.last().unwrap()[finest], 1, "{history:?}");
        // merging goes from coarse to fine: once a level has one box, the coarser ones have one too
        for b in &history {
            for l in 1..finest {
                assert!(b[l] <= b[l + 1], "{history:?}");
            }
        }
    }

    /// The moving feature: flat space in distorted coordinates, x = y + f(y) e_x with f = A exp(−|y − y₀|²/w²),
    /// α = 1, K = 0 and a constant frozen shift β = (v, 0, 0). The exact solution is the initial metric carried
    /// along −β: γ(t, y) = γ₀(y + v t e_x), so χ = (1 + ∂ₓf)^(−2/3) at y + v t e_x. The coarse level's boundary
    /// band is held at its initial values (flat, the bump is far), which is exact.
    const BUMP: (f64, f64, f64) = (0.05, 0.8, 1.0);
    const Y0: [f64; 3] = [1.2, 0.05, -0.03];

    fn bump_grad(y: [f64; 3]) -> [f64; 3] {
        let (amp, w, _) = BUMP;
        let r2: f64 = (0..3).map(|a| (y[a] - Y0[a]).powi(2)).sum();
        let f = amp * (-r2 / (w * w)).exp();
        std::array::from_fn(|a| -2.0 * (y[a] - Y0[a]) / (w * w) * f)
    }

    fn bump_data(y: [f64; 3]) -> ([f64; 6], [f64; 6], f64, [f64; 3]) {
        let d = bump_grad(y);
        let g = [1.0 + 2.0 * d[0] + d[0] * d[0], d[1] + d[0] * d[1], d[2] + d[0] * d[2], 1.0 + d[1] * d[1], d[1] * d[2], 1.0 + d[2] * d[2]];
        (g, [0.0; 6], 1.0, [BUMP.2, 0.0, 0.0])
    }

    fn chi_exact(t: f64, y: [f64; 3]) -> f64 {
        (1.0 + bump_grad([y[0] + BUMP.2 * t, y[1], y[2]])[0]).powf(-2.0 / 3.0)
    }

    /// Evolve the moving feature to t = 2.4 (from x = 1.2 to −1.2) on a coarse level of spacing `h0` (half-width
    /// 5.6) and one finer level, either one fixed box covering the whole path (`adaptive` false) or boxes rebuilt
    /// every 0.2 by the χ criterion (threshold ∝ h0, so the same region is tagged at every resolution). Returns
    /// the largest χ error on the fine level within 0.8 of the feature, the fine level's points at the end, and the number of
    /// regrids that moved boxes.
    fn moving_feature(h0: f64, adaptive: bool) -> (f64, usize, usize) {
        let params = Z4cParams::default().with_shift(crate::spacetime::z4c::Shift::Frozen);
        let n0 = (5.6 / h0).round() as usize * 2 + 1;
        let h1 = 0.5 * h0;
        let fixed_n = (4.0 * (2.8 / h0).ceil()) as usize + 1; // half-width ≥ 2.8 around x = 0
        let mut t = RefinedTree::new(vec![vec![(Z4cGrid::new(n0, h0, Z4cBoundary::Sommerfeld), [0.0; 3])], vec![(Z4cGrid::new(fixed_n, h1, Z4cBoundary::Sommerfeld), [0.0; 3])]]).unwrap();
        t.levels[0][0].grid.set_prescribed_boundary(true);
        t.fill_from_adm(bump_data);
        let s = RegridSettings { criterion: RefineCriterion::ChiGradient, threshold: 0.01 * h0 / 0.4, buffer: 1, ..Default::default() };
        let dt = 0.25 * h0;
        let steps = (2.4 / dt).round() as usize;
        let every = (0.2 / dt).round() as usize;
        let mut moves = 0;
        if adaptive {
            t.regrid(&s, None).unwrap();
            t.fill_from_adm(bump_data);
        }
        for k in 1..=steps {
            t.step(dt, &params, 0.1);
            if adaptive && k % every == 0 {
                let rep = t.regrid(&s, None).unwrap();
                moves += rep.changed as usize;
                if h0 > 0.3 && std::env::var("NR_VERBOSE").is_ok() {
                    println!("  t = {:.1}: {:?}", k as f64 * dt, t.levels[1].iter().map(|nd| (nd.origin[0], nd.grid.n())).collect::<Vec<_>>());
                }
            }
        }
        let time = steps as f64 * dt;
        let c = Y0[0] - BUMP.2 * time;
        let m = (0.8 / h1).round() as i64;
        let mut err = 0.0f64;
        for i in -m..=m {
            for j in -m..=m {
                for k in -m..=m {
                    let y = [(c / h1).round() * h1 + i as f64 * h1, (Y0[1] / h1).round() * h1 + j as f64 * h1, k as f64 * h1];
                    let nd = t.levels[1].iter().find(|nd| nd.contains(y)).expect("the feature left the fine boxes");
                    let idx: Vec<usize> = (0..3).map(|a| ((y[a] - nd.origin[a]) / h1 + (nd.grid.n() - 1) as f64 / 2.0).round() as usize).collect();
                    let e = (nd.grid.get(idx[0], idx[1], idx[2], Z_CHI) - chi_exact(time, y)).abs();
                    err = if e.is_nan() { f64::INFINITY } else { err.max(e) };
                }
            }
        }
        let points = t.levels[1].iter().map(|nd| nd.grid.n().pow(3)).sum();
        (err, points, moves)
    }

    /// The boxes follow the moving feature by regridding: the χ error near it matches the fixed box's at a
    /// fraction of the fine points (coarse resolution; the convergence study is the ignored test below).
    #[test]
    fn boxes_follow_a_moving_feature_by_regridding() {
        let (ef, nf, _) = moving_feature(0.4, false);
        let (ea, na, moves) = moving_feature(0.4, true);
        println!("moving feature, h0 = 0.4: fixed box error {ef:.3e} ({nf} fine points), adaptive {ea:.3e} ({na} points, {moves} regrids moved boxes)");
        assert!(moves >= 3, "{moves} regrids moved boxes");
        assert!(ea < 1.5 * ef && na < nf, "adaptive {ea:e} ({na}) vs fixed {ef:e} ({nf})");
    }

    /// Convergence: halving the spacings, the adaptive run's error falls as the fixed box's (14 Dec 2026: fixed
    /// 2.82e-3 → 2.42e-4, order 3.54; adaptive 2.86e-3 → 2.55e-4, order 3.49).
    #[test]
    #[ignore = "about five minutes; run with --ignored"]
    fn moving_feature_converges() {
        let r: Vec<(f64, f64)> = [0.4, 0.2].iter().map(|&h| (moving_feature(h, false).0, moving_feature(h, true).0)).collect();
        let (of, oa) = ((r[0].0 / r[1].0).log2(), (r[0].1 / r[1].1).log2());
        println!("moving feature: fixed {:.3e} → {:.3e} (order {of:.2}), adaptive {:.3e} → {:.3e} (order {oa:.2})", r[0].0, r[1].0, r[0].1, r[1].1);
        assert!(oa > 3.0 && r[1].1 < 1.5 * r[1].0, "{r:?}");
    }
}
