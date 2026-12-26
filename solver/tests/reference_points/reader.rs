//! Reader of the reference points (`*.txt` beside this file, made by `tools/reference-points`) and the comparison with them; used by
//! the unit tests of the solver (`reference_points_tests.rs`) and of the GPU crate.

use std::collections::BTreeMap;

/// One `point` of a file: its name, its options (`key=value`) and its lines of numbers.
#[derive(Debug, Default, Clone)]
pub struct Point {
    pub name: String,
    pub options: BTreeMap<String, String>,
    values: BTreeMap<String, Vec<f64>>,
}

impl Point {
    pub fn text(&self, key: &str) -> &str {
        self.options.get(key).unwrap_or_else(|| panic!("point '{}' has no option '{key}'", self.name))
    }
    pub fn number(&self, key: &str) -> f64 {
        self.text(key).parse().unwrap()
    }
    pub fn values(&self, key: &str) -> &[f64] {
        self.values.get(key).unwrap_or_else(|| panic!("point '{}' has no line '{key}'", self.name))
    }
    pub fn has(&self, key: &str) -> bool {
        self.values.contains_key(key)
    }
    /// `N` values from `offset` on.
    pub fn array<const N: usize>(&self, key: &str, offset: usize) -> [f64; N] {
        self.values(key)[offset..offset + N].try_into().unwrap()
    }
}

/// The points of a file; at least `least` of them, so that a cut file cannot pass.
pub fn read(file: &str, least: usize) -> Vec<Point> {
    let path = format!("{}/../solver/tests/reference_points/{file}", env!("CARGO_MANIFEST_DIR"));
    let text = std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{path}: {e}"));
    let mut out: Vec<Point> = Vec::new();
    for line in text.lines().filter(|l| !l.starts_with('#')) {
        let mut words = line.split_whitespace();
        let first = words.next().unwrap();
        if first == "point" {
            let name = words.next().unwrap().to_string();
            let options = words.map(|w| w.split_once('=').map(|(k, v)| (k.to_string(), v.to_string())).unwrap()).collect();
            out.push(Point { name, options, values: BTreeMap::new() });
        } else {
            let v: Vec<f64> = words.map(|w| w.parse().unwrap()).collect();
            assert!(v.iter().all(|x| x.is_finite()), "{file}: a number of '{first}' is not finite");
            out.last_mut().unwrap().values.insert(first.to_string(), v);
        }
    }
    assert!(out.len() >= least, "{file}: {} points, expected at least {least}", out.len());
    out
}

/// The largest differences per group of values, against one bound.
pub struct Comparison {
    what: String,
    tolerance: f64,
    worst: BTreeMap<String, (f64, String)>,
    count: usize,
}

impl Comparison {
    pub fn new(what: &str, tolerance: f64) -> Self {
        Self { what: what.into(), tolerance, worst: BTreeMap::new(), count: 0 }
    }

    /// Compares `got` with `want`; the difference counts relative to the largest |want| of the group or to `least`, the size of the
    /// terms that are added up, whichever is larger. A NaN counts as infinitely wrong.
    pub fn group(&mut self, group: &str, place: &str, got: &[f64], want: &[f64], least: f64) {
        assert_eq!(got.len(), want.len(), "{}: {group}", self.what);
        let size = want.iter().fold(least, |m, x| m.max(x.abs()));
        let e = got.iter().zip(want).map(|(a, b)| (a - b).abs() / size).fold(0.0, |m: f64, x| if x.is_nan() { f64::INFINITY } else { m.max(x) });
        self.count += 1;
        let w = self.worst.entry(group.to_string()).or_insert((-1.0, String::new()));
        if e > w.0 {
            *w = (e, place.to_string());
        }
    }

    /// Prints the largest differences and fails with every group beyond the bound.
    pub fn finish(self, least: usize) {
        let list: Vec<String> = self.worst.iter().map(|(g, (e, _))| format!("{g} {e:.1e}")).collect();
        println!("{}: {} comparisons, bound {:.0e}; largest: {}", self.what, self.count, self.tolerance, list.join(", "));
        assert!(self.count >= least, "{}: {} comparisons, expected at least {least}", self.what, self.count);
        let bad: Vec<String> = self.worst.iter().filter(|(_, (e, _))| *e > self.tolerance).map(|(g, (e, p))| format!("{g}: {e:.2e} at {p}")).collect();
        assert!(bad.is_empty(), "{}: beyond {:.0e} of the reference points:\n  {}", self.what, self.tolerance, bad.join("\n  "));
    }
}

/// Points per axis of the small grids ([`grid`]): the middle point has the stencils' three neighbours on every side.
#[allow(dead_code)]
pub const GRID: usize = 7;
/// The same for the generalized harmonic grids, which refuse fewer.
#[allow(dead_code)]
pub const GRID_GH: usize = 11;
/// Their spacing: a power of two, so that the coordinates are exact.
#[allow(dead_code)]
pub const SPACING: f64 = 0.25;

/// Values, first and second derivatives of `nf` fields at a point (`d1`: by axis, then field; `d2`: xx, xy, xz, yy, yz, zz of the leading
/// fields; the rest have none) as a small grid of the quadratic polynomials with these derivatives, point by point. Fourth-order
/// differences are exact on them up to rounding, and the sixth differences of the dissipation vanish, so the solver's right-hand side
/// at the middle point is the one of the reference point.
#[allow(dead_code)]
pub fn grid(n: usize, u: &[f64], d1: &[f64], d2: &[f64]) -> Vec<f64> {
    let nf = u.len();
    let n2 = d2.len() / 6;
    let mut out = Vec::with_capacity(n * n * n * nf);
    let c = |i: usize| (i as f64 - (n / 2) as f64) * SPACING;
    for ix in 0..n {
        for iy in 0..n {
            for iz in 0..n {
                let x = [c(ix), c(iy), c(iz)];
                for f in 0..nf {
                    let mut v = 0.0;
                    if f < n2 {
                        for (k, (a, b)) in [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)].into_iter().enumerate() {
                            v += if a == b { 0.5 } else { 1.0 } * d2[k * n2 + f] * (x[a] * x[b]);
                        }
                    }
                    for a in 0..3 {
                        v += d1[a * nf + f] * x[a];
                    }
                    out.push(u[f] + v);
                }
            }
        }
    }
    out
}

/// The index of the middle point of an n³ grid.
#[allow(dead_code)]
pub const fn middle(n: usize) -> usize {
    n * n * n / 2
}

/// The comparisons of the fluid's points. Every value is measured against the terms it is made of: a momentum component along axis i in
/// units of √γ_ii, everything against the energy (D and the energy differ by up to five decades, and a small momentum is a difference
/// of large terms).
#[allow(dead_code)]
pub mod fluid {
    use super::{Comparison, Point};

    const DIAGONAL: [usize; 3] = [0, 3, 5];

    /// The lengths √γ_ii of the axes.
    fn axes(s: &Point) -> [f64; 3] {
        DIAGONAL.map(|c| s.values("metric")[c].sqrt())
    }

    pub struct Sizes {
        /// of D, S_i, τ
        pub u: [f64; 5],
        /// the speed of light along each axis
        pub light: [f64; 3],
        /// of the sources
        pub source: f64,
    }

    impl Sizes {
        /// `gi`: the inverse metric.
        pub fn of(s: &Point, gi: &[f64; 6]) -> Self {
            let u: [f64; 5] = s.array("conserved", 0);
            let e = u[0] + u[4].abs();
            let axis = axes(s);
            let m = s.values("metric");
            let light = std::array::from_fn(|a| m[12] * gi[DIAGONAL[a]].sqrt() + m[13 + a].abs());
            let up = DIAGONAL.iter().fold(1.0f64, |x, &c| x.max(gi[c])) * axis.iter().fold(1.0f64, |x, a| x.max(*a));
            Self { u: [e, e * axis[0], e * axis[1], e * axis[2], e], light, source: 10.0 * e * up }
        }
    }

    /// Conserved variables, fluxes, speeds (where they are the exact ones) and sources of one point: 5 + 15 + 2 (+ 3) comparisons.
    #[allow(clippy::too_many_arguments)]
    pub fn check_point(c: &mut Comparison, speeds: Option<&mut Comparison>, s: &Point, gi: &[f64; 6], place: &str, u: &[f64], flux: impl Fn(usize) -> ([f64; 5], f64, f64), source: &[f64]) {
        let z = Sizes::of(s, gi);
        let want = s.values("conserved");
        let along = [0, 1, 2].map(flux);
        for v in 0..5 {
            let name = ["D", "S", "S", "S", "tau"][v];
            c.group(name, place, &u[v..=v], &want[v..=v], z.u[v]);
            for (a, face) in along.iter().enumerate() {
                c.group(&format!("flux of {name}"), place, &face.0[v..=v], &s.values("fluxes")[5 * a + v..=5 * a + v], z.u[v] * z.light[a]);
            }
        }
        c.group("source of D", place, &source[..1], &[0.0], z.source);
        c.group("sources", place, &source[1..5], &s.values("sources")[1..], z.source);
        if let Some(q) = speeds {
            for (a, face) in along.iter().enumerate() {
                q.group("speeds", place, &[face.1, face.2], &s.values("speeds")[2 * a..2 * a + 2], z.light[a]);
            }
        }
    }

    /// The bound for fluxes across jumps, relative to [`check_flux`]'s sizes: the smoothness indicators of WENO-Z are differences of squares, and
    /// the contact's speed a root of a quadratic equation.
    pub const JUMPS: f64 = 1e-11;
    /// The bound for recovered primitives in units of the `loss` of the reference points (the input's rounding alone gives 1e-16): the
    /// solver iterates to about 1e-14 of the enthalpy or 1e-12 of the pressure.
    pub const RECOVERY: f64 = 1e-11;

    /// A flux of a face, each component against the largest, momenta in units of √γ_ii.
    pub fn check_flux(c: &mut Comparison, name: &str, s: &Point, place: &str, got: &[f64], want: &[f64]) {
        let axis = axes(s);
        let size = |v: usize| if (1..4).contains(&v) { axis[v - 1] } else { 1.0 };
        let flow = (0..5).fold(0.0f64, |x, v| x.max((want[v] / size(v)).abs()));
        for v in 0..5 {
            c.group(name, place, &got[v..=v], &want[v..=v], flow * size(v));
        }
    }

    /// The states left and right of a face (2 comparisons per scheme).
    pub fn check_states(c: &mut Comparison, s: &Point, scheme: &str, place: &str, l: &[f64; 5], r: &[f64; 5]) {
        for (side, got) in [("left", l), ("right", r)] {
            let want = s.values(&format!("{side}_{scheme}"));
            for v in 0..5 {
                let cells = (0..6).fold(0.0f64, |m, k| m.max(s.values("cells")[5 * k + v].abs()));
                c.group(&format!("{scheme}, states"), place, &got[v..=v], &want[v..=v], cells);
            }
        }
    }

    /// The flux without and with the positivity limiter, which changes it only where the file says so.
    #[allow(clippy::too_many_arguments)]
    pub fn check_fluxes(c: &mut Comparison, s: &Point, scheme: &str, solver: &str, place: &str, plain: &[f64], positive: &[f64]) {
        let key = format!("{solver}_{scheme}");
        check_flux(c, solver, s, place, plain, s.values(&key));
        let limited = format!("{key}_positive");
        let name = if s.has(&limited) { "limited" } else { "not limited" };
        check_flux(c, name, s, place, positive, s.values(if s.has(&limited) { &limited } else { &key }));
    }

    /// ρ, v^i, p found again (5 comparisons).
    pub fn check_recovery(c: &mut Comparison, s: &Point, place: &str, q: &[f64; 5]) {
        let field = if s.number("with_field") == 1.0 { ", with field" } else { "" };
        for v in 0..5 {
            c.group(&format!("{}{field}", ["rho", "v", "v", "v", "p"][v]), place, &q[v..=v], &s.values("primitives")[v..=v], s.values("loss")[v]);
        }
    }

    /// What the spacetime receives: E, S_i, S_ij, S (11 comparisons).
    pub fn check_stress(c: &mut Comparison, name: &str, s: &Point, place: &str, got: &[f64]) {
        let (want, axis) = (s.values("stress"), axes(s));
        let e = want[0];
        c.group(&format!("E{name}"), place, &got[..1], &want[..1], e);
        c.group(&format!("trace{name}"), place, &got[10..11], &want[10..], e);
        for i in 0..3 {
            c.group(&format!("S_i{name}"), place, &got[1 + i..2 + i], &want[1 + i..2 + i], e * axis[i]);
        }
        for (k, (i, j)) in [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)].into_iter().enumerate() {
            c.group(&format!("S_ij{name}"), place, &got[4 + k..5 + k], &want[4 + k..5 + k], e * axis[i] * axis[j]);
        }
    }

    /// A_i and Φ̃ of a reference point (linear in the coordinates) on the staggered entries of a block of d³ cells, its origin at the
    /// middle vertex; and the entry of that vertex.
    pub fn potential_on_a_block(p: &[f64], d: usize, h: f64) -> (Vec<f64>, usize) {
        let n = d + 1;
        let nv = n * n * n;
        let mut mag = vec![0.0; 4 * nv];
        for v in 0..nv {
            let c = [v / (n * n), (v / n) % n, v % n];
            for i in 0..4 {
                let x: [f64; 3] = std::array::from_fn(|a| (c[a] as f64 - (d / 2) as f64 + if a == i { 0.5 } else { 0.0 }) * h);
                let (at, slope) = if i < 3 { (p[i], &p[3 + 3 * i..6 + 3 * i]) } else { (p[12], &p[13..16]) };
                mag[i * nv + v] = at + (0..3).map(|a| slope[a] * x[a]).sum::<f64>();
            }
        }
        (mag, ((d / 2) * n + d / 2) * n + d / 2)
    }

    /// Four states that meet at the edge above the middle vertex of a block of d³ cells: A_i and Φ̃ = 0 on the staggered entries, and the quadrant
    /// (0 to 3) of every cell.
    pub fn edge_on_a_block(s: &Point, d: usize, h: f64) -> (Vec<f64>, Vec<usize>) {
        let axis = s.number("axis") as usize;
        let (a, b) = ((axis + 1) % 3, (axis + 2) % 3);
        let k: [f64; 5] = s.array("slopes", 0);
        let n = d + 1;
        let nv = n * n * n;
        let mut mag = vec![0.0; 4 * nv];
        for v in 0..nv {
            let x = [v / (n * n), (v / n) % n, v % n].map(|c| (c as f64 - (d / 2) as f64) * h);
            mag[axis * nv + v] = if x[a] < 0.0 { k[0] } else { k[1] } * x[a] + if x[b] < 0.0 { k[2] } else { k[3] } * x[b];
            mag[b * nv + v] = k[4] * x[a];
        }
        let quadrant = |c: usize| {
            let c = [c / (d * d), (c / d) % d, c % d];
            2 * usize::from(c[a] >= d / 2) + usize::from(c[b] >= d / 2)
        };
        (mag, (0..d * d * d).map(quadrant).collect())
    }

    /// The rate of A along the edge (1 comparison).
    pub fn check_edge(c: &mut Comparison, s: &Point, place: &str, km: &[f64], middle: usize) {
        let at = s.number("axis") as usize * (km.len() / 4) + middle;
        c.group("d_t A at an edge", place, &km[at..=at], s.values("rate"), s.values("slopes").iter().fold(0.0, |m, x| m.max(x.abs())));
    }

    /// The rates of A_i and Φ̃ at the middle vertex and the three edges above it (4 comparisons).
    pub fn check_potential_rates(c: &mut Comparison, s: &Point, place: &str, km: &[f64], middle: usize) {
        let want = s.values("potential_rates");
        let nv = km.len() / 4;
        let shift = s.values("metric")[13..16].iter().fold(0.0f64, |x, b| x.max(b.abs()));
        let size = s.values("potential")[..16].iter().fold(0.0f64, |x, y| x.max(y.abs())) * (1.0 + shift);
        for i in 0..4 {
            c.group(if i < 3 { "d_t A" } else { "d_t Phi" }, place, &km[i * nv + middle..=i * nv + middle], &want[i..=i], size);
        }
    }
}

/// What a grid does to its fields (`operators.txt`): the noise of `operators.py`, and the comparisons of the Z4 family's grids.
#[allow(dead_code)]
pub mod operators {
    use super::{read, Comparison, Point, SPACING};

    /// The value of the noise number `k`: a multiple of 2⁻¹⁹ in [−1, 1).
    fn noise(k: usize) -> f64 {
        let mut s = (k as u32).wrapping_add(20261233).wrapping_mul(2654435761);
        s ^= s >> 15;
        s = s.wrapping_mul(2246822519);
        s ^= s >> 13;
        ((s & 0xfffff) as i32 - 524288) as f64 / 524288.0
    }

    /// n³ points of the values `base`, with noise of 1/16 on the fields that `noisy` names.
    pub fn field(n: usize, base: &[f64], noisy: impl Fn(usize) -> bool) -> Vec<f64> {
        let nf = base.len();
        (0..n * n * n * nf).map(|k| base[k % nf] + if noisy(k % nf) { noise(k) / 16.0 } else { 0.0 }).collect()
    }

    /// The index of a point written i,j,k in an n³ grid.
    pub fn place(s: &Point, key: &str, n: usize) -> (usize, [usize; 3]) {
        let i: Vec<usize> = s.text(key).split(',').map(|k| k.parse().unwrap()).collect();
        ((i[0] * n + i[1]) * n + i[2], [i[0], i[1], i[2]])
    }

    /// The first `nf` of the 31 fields of [`flat`], with the noise of all 31 (the reference values are for this noise).
    fn first(n: usize, nf: usize, noisy: impl Fn(usize) -> bool) -> Vec<f64> {
        field(n, &flat(), noisy).chunks_exact(31).flat_map(|r| r[..nf].to_vec()).collect()
    }

    /// Flat space in the 22 fields of the Z4 family, then nine fields of matter.
    pub fn flat() -> [f64; 31] {
        let mut b = [0.0; 31];
        for f in [0, 1, 4, 6, 18] {
            b[f] = 1.0;
        }
        b
    }

    /// A right-hand side to be taken: of a periodic box or, with `edge`, of an open one, whose outer band follows the radiative condition alone
    /// or with the rate inside times this power of the radii's ratio; 1+log slicing (or harmonic) and a shift that answers to G^i alone.
    #[derive(Default, Clone, Copy)]
    pub struct Case {
        pub n: usize,
        pub sigma: f64,
        pub by_shift: f64,
        pub root: bool,
        pub edge: Option<Option<f64>>,
        pub harmonic_slicing: bool,
    }

    /// The Z4 family's grid: `rates(data, case)` for data of `nf` fields per point, 22 or 31. With 31 the last nine are a matter without stress-energy
    /// whose rates 3k + f are ∂_k of its field f. `bound` for the fourth-order differences of numbers of order 1/16 on a spacing of 1/4.
    pub fn check_z4(what: &str, bound: f64, nf: usize, mut rates: impl FnMut(&[f64], &Case) -> Vec<f64>) {
        let points = read("operators.txt", 100);
        let of = |name: &str| points.iter().filter(|p| p.name == name).cloned().collect::<Vec<_>>();
        let mut c = Comparison::new(what, bound);
        let case = Case { n: 8, ..Default::default() };
        let whole = first(8, nf, |_| true);
        let quiet = rates(&whole, &case);
        // along a constant shift: the terms that carry it are the advection and nothing else
        let still = {
            let mut d = whole.clone();
            d.chunks_exact_mut(nf).for_each(|r| r[19..22].fill(0.0));
            d
        };
        let without = rates(&still, &case);
        for some in of("advection").chunks(4) {
            let mut d = still.clone();
            d.chunks_exact_mut(nf).for_each(|r| r[19..22].copy_from_slice(some[0].values("beta")));
            let with = rates(&d, &case);
            for s in some {
                let p = place(s, "at", 8).0 * nf;
                assert_eq!(s.values("beta"), some[0].values("beta"));
                let got: Vec<f64> = (0..22).map(|f| with[p + f] - without[p + f]).collect();
                let mut want = s.values("rates").to_vec();
                if what.contains("bssn") {
                    want[14] = 0.0; // BSSN has no Θ
                }
                c.group("advection", &format!("{:?} {:?}", s.options, s.values("beta")), &got, &want, 1.0);
            }
        }
        for s in of("dissipation") {
            let p = place(&s, "at", 8).0 * nf;
            let with = rates(&whole, &Case { sigma: s.number("sigma"), by_shift: s.number("by_shift"), root: s.text("root") == "1", ..case });
            let got: Vec<f64> = (0..nf).map(|f| with[p + f] - quiet[p + f]).collect();
            c.group("dissipation", &format!("{:?}", s.options), &got, &s.values("rates")[..nf], 1.0);
        }
        for (name, noisy) in [("lapse", 18..19), ("shift", 19..22)] {
            let r = rates(&first(8, nf, |f| noisy.contains(&f)), &case);
            for s in of(name) {
                let p = place(&s, "at", 8).0 * nf;
                c.group(&format!("{name} alone"), &format!("{:?}", s.options), &r[p..p + 22], s.values("rates"), 1.0);
            }
        }
        if nf == 31 {
            for s in of("matter") {
                let p = place(&s, "at", 8).0 * nf;
                c.group("derivatives for matter", &format!("{:?}", s.options), &quiet[p + 22..p + 31], s.values("derivatives"), 1.0);
            }
        }
        check_edge(&mut c, "edge", 9, &first(9, nf, |_| true), |d, power| rates(d, &Case { n: 9, edge: Some(power), ..Default::default() }));
        c.finish(32 + 16 + 8 + 24);
    }

    /// The outer band: `rates(data, power)` against the radiative condition, and with the rate inside at powers 1 and 2.
    pub fn check_edge(c: &mut Comparison, name: &str, n: usize, d: &[f64], mut rates: impl FnMut(&[f64], Option<f64>) -> Vec<f64>) {
        let nf = d.len() / n.pow(3);
        for power in [None, Some(1.0), Some(2.0)] {
            let r = rates(d, power);
            for s in read("operators.txt", 100).iter().filter(|s| s.name == name) {
                let (p, q) = (place(s, "at", n).0 * nf, place(s, "inside", n).0 * nf);
                let (at, inside) = (s.values("condition"), s.values("condition_inside"));
                let fall = power.map_or(0.0, |k| s.number("ratio").powf(k));
                let want: Vec<f64> = (0..nf).map(|f| at[f] + if fall > 0.0 { fall * (r[q + f] - inside[f]) } else { 0.0 }).collect();
                c.group(&format!("outer edge, power {power:?}"), &format!("{:?}", s.options), &r[p..p + nf], &want, 1.0);
            }
        }
    }

    /// The spacing of all these grids.
    pub const H: f64 = SPACING;
}
