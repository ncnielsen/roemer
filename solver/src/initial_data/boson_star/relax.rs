//! Equilibrium boson stars by relaxation, for the stars that shooting from the centre cannot reach.
//!
//! In a star with a thin wall the field stays close to a constant for many decay lengths before it falls. Shooting must then hold the frequency to more
//! digits than double precision has. Here the whole profile is unknown at once: the star is cut into segments of about 0.05, and Newton's method makes
//! the state at the end of each (the same Runge–Kutta steps as in shooting) equal to the state at the start of the next. An error cannot grow over
//! more than one segment.
//!
//! Unknowns at each node: (m, Φ, A, η, ω²), with ω² constant along r. Conditions: m = Φ = η = 0 at the centre, the field's decay
//! η = −A (√(1 − ω² e^(−2Φ)) + 1/(X r)) at the outer end, and one that names the star: the central amplitude, the radius at which the field has
//! half its central value, or the frequency. With them the family can be followed through its turning points: where one turns back, another goes on.

use super::{rk4, Potential, SolveOptions};

const N: usize = 5;
type Node = [f64; N];

/// Length of a segment.
const SEGMENT: f64 = 0.05;
/// The field at the outer end, relative to the centre, lies between these.
const OUTER: (f64, f64) = (1e-11, 1e-8);
/// Radial step while the family is followed; the star asked for is then solved with the caller's.
const COARSE: f64 = 0.025;

/// Relative distance of the central amplitude from a turning point below which the radial step decides whether the stars exist.
const TURNING: f64 = 1e-7;

/// Which condition names the star.
#[derive(Clone, Copy)]
enum Name {
    Centre(f64),
    /// ω² (with Φ(0) = 0).
    Frequency(f64),
    /// Field value at a node.
    At(usize, f64),
}

/// A star as the values at its nodes, `h` apart, each segment of `steps` Runge–Kutta steps.
#[derive(Clone)]
pub(super) struct Profile {
    h: f64,
    steps: usize,
    nodes: Vec<Node>,
}

/// Solve the banded system of `n` rows with `KL` entries below and `KU` above the diagonal, by elimination with partial pivoting.
/// `a[row][col − row + KL]`; the solution replaces `b`. False if the matrix is singular.
const KL: usize = 8;
const KU: usize = 6;
const WIDTH: usize = 2 * KL + KU + 1;
fn solve_banded(a: &mut [[f64; WIDTH]], b: &mut [f64]) -> bool {
    let n = b.len();
    for c in 0..n {
        let last = (c + KL).min(n - 1);
        // rows are stored from column row − KL on; column c of row r is entry c + KL − r
        let p = (c..=last).max_by(|&i, &j| a[i][c + KL - i].abs().total_cmp(&a[j][c + KL - j].abs())).unwrap();
        let pivot = a[p][c + KL - p];
        if !(pivot.abs() > 0.0 && pivot.is_finite()) {
            return false;
        }
        let right = (c + KL + KU).min(n - 1);
        if p != c {
            for j in c..=right {
                let (x, y) = (a[c][j + KL - c], a[p][j + KL - p]);
                a[c][j + KL - c] = y;
                a[p][j + KL - p] = x;
            }
            b.swap(c, p);
        }
        for r in c + 1..=last {
            let f = a[r][c + KL - r] / pivot;
            if f != 0.0 {
                for j in c..=right {
                    a[r][j + KL - r] -= f * a[c][j + KL - c];
                }
                b[r] -= f * b[c];
            }
        }
    }
    for r in (0..n).rev() {
        let mut s = b[r];
        for j in r + 1..=(r + KL + KU).min(n - 1) {
            s -= a[r][j + KL - r] * b[j];
        }
        b[r] = s / a[r][KL];
    }
    b.iter().all(|v| v.is_finite())
}

impl Profile {
    /// The state after segment `k`, started from `y`.
    fn across(&self, k: usize, y: &Node, pot: &Potential) -> Node {
        let dr = self.h / self.steps as f64;
        let mut s = [y[0], y[1], y[2], y[3], 0.0];
        for i in 0..self.steps {
            s = rk4((k * self.steps + i) as f64 * dr, &s, dr, y[4], pot);
        }
        [s[0], s[1], s[2], s[3], y[4]]
    }

    /// Violation of the outer condition.
    fn outer(&self, y: &Node) -> f64 {
        let r = (self.nodes.len() - 1) as f64 * self.h;
        y[3] + y[2] * ((1.0 - y[4] * (-2.0 * y[1]).exp()).sqrt() + (1.0 - 2.0 * y[0] / r).sqrt() / r)
    }

    /// Violation of all conditions, in the order of the rows, and the greatest of them in the scale of its variable.
    fn residual(&self, name: Name, pot: &Potential) -> (Vec<f64>, f64) {
        let y = &self.nodes;
        let mut f = vec![y[0][0], y[0][1], y[0][3]];
        match name {
            Name::Centre(a) => f.push(y[0][2] - a),
            Name::Frequency(w2) => f.push(y[0][4] - w2),
            Name::At(..) => {}
        }
        for k in 0..y.len() - 1 {
            if let Name::At(p, a) = name {
                if p == k {
                    f.push(y[k][2] - a);
                }
            }
            let e = self.across(k, &y[k], pot);
            f.extend((0..N).map(|i| e[i] - y[k + 1][i]));
        }
        f.push(self.outer(&y[y.len() - 1]));
        let size = f.iter().fold(0.0f64, |s, v| if v.is_finite() { s.max(v.abs()) } else { f64::INFINITY });
        (f, size)
    }

    /// Newton's method from this profile; the number of iterations, or None if it does not converge.
    fn newton(&mut self, name: Name, pot: &Potential) -> Option<usize> {
        let centre = self.nodes[0][2];
        let (mut f, mut size) = self.residual(name, pot);
        for iteration in 1..=15 {
            if !size.is_finite() {
                return None;
            }
            let n = f.len();
            let mut a = vec![[0.0; WIDTH]; n];
            let mut put = |row: usize, col: usize, v: f64| a[row][col + KL - row] = v;
            put(0, 0, 1.0);
            put(1, 1, 1.0);
            put(2, 3, 1.0);
            let mut row = 3;
            let column = match name {
                Name::Centre(_) => Some(2),
                Name::Frequency(_) => Some(4),
                Name::At(..) => None,
            };
            if let Some(c) = column {
                put(3, c, 1.0);
                row = 4;
            }
            let scale = [1.0, 1.0, centre, centre, 1.0];
            let last = self.nodes.len() - 1;
            for k in 0..last {
                if matches!(name, Name::At(p, _) if p == k) {
                    put(row, N * k + 2, 1.0);
                    row += 1;
                }
                for j in 0..N {
                    let d = 1e-6 * scale[j];
                    let (mut up, mut down) = (self.nodes[k], self.nodes[k]);
                    up[j] += d;
                    down[j] -= d;
                    let (u, v) = (self.across(k, &up, pot), self.across(k, &down, pot));
                    for i in 0..N {
                        put(row + i, N * k + j, (u[i] - v[i]) / (2.0 * d));
                    }
                }
                for i in 0..N {
                    put(row + i, N * (k + 1) + i, -1.0);
                }
                row += N;
            }
            for j in 0..N {
                let d = 1e-6 * scale[j];
                let (mut up, mut down) = (self.nodes[last], self.nodes[last]);
                up[j] += d;
                down[j] -= d;
                put(row, N * last + j, (self.outer(&up) - self.outer(&down)) / (2.0 * d));
            }
            let mut step: Vec<f64> = f.iter().map(|v| -v).collect();
            if !solve_banded(&mut a, &mut step) {
                return None;
            }
            let change = step.iter().enumerate().fold(0.0f64, |s, (i, v)| s.max((v / scale[i % N]).abs()));
            let mut part = 1.0;
            loop {
                let mut next = self.clone();
                for (i, v) in step.iter().enumerate() {
                    next.nodes[i / N][i % N] += part * v;
                }
                let (g, s) = next.residual(name, pot);
                if s < size || (s.is_finite() && change < 1e-9) {
                    (self.nodes, f, size) = (next.nodes, g, s);
                    break;
                }
                part *= 0.5;
                if part < 1e-2 {
                    return None;
                }
            }
            if part == 1.0 && change < 1e-9 {
                return Some(iteration);
            }
        }
        None
    }

    /// The state at radius r (cubic between the nodes; the exponential tail beyond them).
    fn at(&self, r: f64) -> Node {
        let last = self.nodes.len() - 1;
        let x = r / self.h;
        if x >= last as f64 {
            let (y, end) = (self.nodes[last], last as f64 * self.h);
            let kappa = (1.0 - y[4] * (-2.0 * y[1]).exp()).max(1e-6).sqrt();
            let t = end / r * (-kappa * (r - end)).exp();
            return [y[0], y[1] + 0.5 * ((1.0 - 2.0 * y[0] / r) / (1.0 - 2.0 * y[0] / end)).ln(), y[2] * t, y[3] * t, y[4]];
        }
        let i0 = (x.floor() as usize).saturating_sub(1).min(last - 3);
        let mut v = [0.0; N];
        for a in 0..4 {
            let w: f64 = (0..4).filter(|&b| b != a).map(|b| (x - (i0 + b) as f64) / (a as f64 - b as f64)).product();
            for (v, y) in v.iter_mut().zip(&self.nodes[i0 + a]) {
                *v += w * y;
            }
        }
        v
    }

    /// Radius at which the field has half its central value.
    fn half_radius(&self) -> f64 {
        let half = 0.5 * self.nodes[0][2];
        let k = self.nodes.iter().position(|y| y[2] < half).unwrap_or(self.nodes.len() - 1).max(1);
        let (a, b) = (self.nodes[k - 1][2], self.nodes[k][2]);
        (k as f64 - (half - b) / (a - b)) * self.h
    }

    /// The same star on nodes that end where the field is small enough, and not much later.
    fn fitted(&self, dr: f64) -> Self {
        let centre = self.nodes[0][2];
        let steps = ((SEGMENT / dr).round() as usize).max(1);
        let h = steps as f64 * dr;
        let mut nodes = Vec::new();
        // what decays more slowly than this is no star
        let far = 100.0 + 15.0 * self.half_radius();
        for k in 0.. {
            let y = self.at(k as f64 * h);
            nodes.push(y);
            if k > 8 && (y[2].abs() < 10.0 * OUTER.0 * centre || k as f64 * h > far) {
                break;
            }
        }
        nodes[0][0] = 0.0;
        Self { h, steps, nodes }
    }

    /// False if the field at the outer end is too large to be cut off there, or needlessly small.
    fn fits(&self) -> bool {
        let e = self.nodes[self.nodes.len() - 1][2].abs() / self.nodes[0][2];
        (OUTER.0..OUTER.1).contains(&e)
    }

    /// Newton's method on nodes that fit the star.
    fn solved(&self, name: impl Fn(&Self) -> Name, dr: f64, pot: &Potential) -> Option<(Self, usize)> {
        let mut p = self.fitted(dr);
        for _ in 0..4 {
            let n = p.newton(name(&p), pot)?;
            // the ground state only: no node
            if p.nodes.iter().any(|y| !(y[2] > 0.0)) {
                return None;
            }
            if p.fits() {
                return Some((p, n));
            }
            p = p.fitted(dr);
        }
        None
    }

    fn with_centre(&self, a: f64, dr: f64, pot: &Potential) -> Option<(Self, usize)> {
        let f = a / self.nodes[0][2];
        let mut seed = self.clone();
        for y in seed.nodes.iter_mut() {
            y[2] *= f;
            y[3] *= f;
        }
        seed.solved(|_| Name::Centre(a), dr, pot)
    }

    /// Starting values on the line through `before` and this star, `t` times their distance beyond this one. Values are compared at the same part of
    /// the half radius inside it and at the same distance from it outside, so that a wall which moves stays a wall.
    fn beyond(&self, before: &Self, t: f64) -> Self {
        let (r1, r0) = (self.half_radius(), before.half_radius());
        let r = r1 * (r1 / r0).powf(t);
        let n = ((self.nodes.len() as f64 * self.h + r - r1) / self.h).ceil() as usize;
        let nodes = (0..n.max(8))
            .map(|k| {
                let x = k as f64 * self.h;
                let from = |old: f64| if x < r { x * old / r } else { x - r + old };
                let (y, z) = (self.at(from(r1)), before.at(from(r0)));
                let f = if y[2] > 0.0 && z[2] > 0.0 { (y[2] / z[2]).powf(t).clamp(0.2, 5.0) } else { 1.0 };
                [y[0] + t * (y[0] - z[0]), y[1] + t * (y[1] - z[1]), y[2] * f, y[3] * f, y[4] * (y[4] / z[4]).powf(t)]
            })
            .collect();
        Self { h: self.h, steps: self.steps, nodes }
    }

    /// Logarithms of what can name a star: central amplitude, half radius, frequency.
    fn place(&self) -> [f64; 3] {
        [self.centre().ln(), self.half_radius().ln(), 0.5 * self.nodes[0][4].ln()]
    }

    fn centre(&self) -> f64 {
        self.nodes[0][2]
    }

    /// ω with Φ(0) = 0, and the state [m, Φ, A, η, ln f] at every radial step.
    pub(super) fn unrolled(&self, pot: &Potential) -> (f64, Vec<[f64; 5]>) {
        let dr = self.h / self.steps as f64;
        let w2 = self.nodes[0][4];
        let mut out = Vec::with_capacity((self.nodes.len() - 1) * self.steps + 1);
        let mut lnf = 0.0;
        for k in 0..self.nodes.len() - 1 {
            let y = self.nodes[k];
            let mut s = [y[0], y[1], y[2], y[3], lnf];
            for i in 0..self.steps {
                out.push(s);
                s = rk4((k * self.steps + i) as f64 * dr, &s, dr, w2, pot);
            }
            lnf = s[4];
        }
        let y = self.nodes[self.nodes.len() - 1];
        out.push([y[0], y[1], y[2], y[3], lnf]);
        (w2.sqrt(), out)
    }
}

/// A shooting solution as a starting profile: up to where the two bracketing solutions part, then the exponential tail.
/// With it the field there relative to the centre: how far shooting got.
fn from_shooting(pot: &Potential, a_ctr: f64, o: &SolveOptions) -> Option<(Profile, f64)> {
    let s = super::shooting(pot, a_ctr, o).ok()?;
    let steps = ((SEGMENT / o.dr).round() as usize).max(1);
    let nodes: Vec<Node> = s.profile[..=s.matched].iter().step_by(steps).map(|y| [y[0], y[1], y[2], y[3], s.w * s.w]).collect();
    (nodes.len() > 4).then_some((Profile { h: steps as f64 * o.dr, steps, nodes }, s.profile[s.matched][2] / a_ctr))
}

/// The self-interacting star of central amplitude `a_ctr`, reached from a weaker interaction at the same amplitude (there is one star at each).
fn from_weaker(lambda: f64, a_ctr: f64, o: &SolveOptions) -> Result<Profile, String> {
    let coarse = SolveOptions { dr: COARSE, r_max: o.r_max };
    let pot = |lambda| Potential::SelfInteracting { lambda };
    let mut l = lambda;
    let mut p = loop {
        l *= 0.5;
        if l < 1.0 {
            return Err("no star with a weaker self-interaction was found to start from".into());
        }
        if let Some((p, _)) = from_shooting(&pot(l), a_ctr, &coarse).filter(|(_, reached)| *reached < super::REACHED) {
            if let Some((p, _)) = p.with_centre(a_ctr, COARSE, &pot(l)) {
                break p;
            }
        }
    };
    let mut factor: f64 = 1.2;
    while l < lambda {
        let next = (l * factor).min(lambda);
        match p.with_centre(a_ctr, COARSE, &pot(next)) {
            Some((q, _)) => (l, p) = (next, q),
            None if factor > 1.0001 => factor = factor.sqrt(),
            None => return Err(format!("the star could be followed only to a self-interaction of {l:.1}")),
        }
    }
    p.with_centre(a_ctr, o.dr, &pot(lambda)).map(|(p, _)| p).ok_or_else(|| "the solution does not converge with this radial step".into())
}

/// A piece of the family between two of its stars. Which star it is within the piece is told by its half radius or its frequency, whichever changes more:
/// these go on where the central amplitude turns, so two stars of the same central amplitude differ in them.
struct Piece<'a> {
    from: &'a Profile,
    to: &'a Profile,
    /// Index in [`Profile::place`].
    by: usize,
}

impl<'a> Piece<'a> {
    fn new(from: &'a Profile, to: &'a Profile) -> Self {
        let (a, b) = (from.place(), to.place());
        let by = if (b[2] - a[2]).abs() > (b[1] - a[1]).abs() { 2 } else { 1 };
        Self { from, to, by }
    }

    /// The piece from `from` over `middle` to `to`, named by what puts `middle` between the two, if anything does.
    fn over(from: &'a Profile, middle: &Profile, to: &'a Profile) -> Self {
        let first = Self::new(from, to);
        let other = Self { from, to, by: 3 - first.by };
        if !first.holds(middle) && other.holds(middle) {
            other
        } else {
            first
        }
    }

    /// Where the star lies on the piece: 0 at its beginning, 1 at its end.
    fn part(&self, s: &Profile) -> f64 {
        let (a, b, x) = (self.from.place()[self.by], self.to.place()[self.by], s.place()[self.by]);
        (x - a) / (b - a)
    }

    fn holds(&self, s: &Profile) -> bool {
        let x = self.part(s);
        x > 0.0 && x < 1.0
    }

    /// A star of the piece at about the part `x`, its central amplitude being what it comes out as.
    fn star(&self, x: f64, pot: &Potential) -> Option<Profile> {
        let seed = self.to.beyond(self.from, x - 1.0);
        let r = seed.half_radius();
        let found = if self.by == 2 {
            seed.solved(|_| Name::Frequency(seed.nodes[0][4]), COARSE, pot)
        } else {
            let name = |p: &Profile| {
                let k = ((r / p.h).round() as usize).min(p.nodes.len() - 2);
                Name::At(k, seed.at(k as f64 * p.h)[2])
            };
            seed.solved(name, COARSE, pot)
        };
        found.map(|(s, _)| s).filter(|s| self.holds(s))
    }

    /// The star of central amplitude `a` on this piece, whose ends lie on either side of it.
    fn crossing(&self, a: f64, o: &SolveOptions, pot: &Potential) -> Result<Profile, String> {
        // with the caller's step it must still be a star of this piece
        let fine = |s: Profile| s.with_centre(a, o.dr, pot).map(|(s, _)| s).filter(|s| self.holds(s));
        let t = (a / self.to.centre()).ln() / (self.to.centre() / self.from.centre()).ln();
        if let Some(s) = self.to.beyond(self.from, t).with_centre(a, COARSE, pot).filter(|(s, _)| self.holds(s)).and_then(|(s, _)| fine(s)) {
            return Ok(s);
        }
        // near a turning point the central amplitude hardly tells the stars apart: close in on it by stars named otherwise
        let (mut low, mut high) = (self.from.clone(), self.to.clone());
        for i in 0..60 {
            let (l, h) = (low.centre() - a, high.centre() - a);
            let piece = Piece { from: &low, to: &high, by: self.by };
            // by turns the secant and the middle
            let x = if i % 2 == 0 { (l / (l - h)).clamp(0.05, 0.95) } else { 0.5 };
            let Some(s) = piece.star(x, pot).or_else(|| piece.star(0.5 * x, pot)) else { break };
            if let Some(s) = s.with_centre(a, COARSE, pot).filter(|(s, _)| piece.holds(s)).and_then(|(s, _)| fine(s)) {
                return Ok(s);
            }
            if (s.centre() < a) == (low.centre() < a) {
                low = s;
            } else {
                high = s;
            }
        }
        Err(format!("next to the central amplitude {a:.8} the family of stars turns, and the stars there could not be told apart. Try another central amplitude"))
    }
}

/// The star with the largest (`sign` = 1) or smallest (−1) central amplitude on the family from `p` over `q` to `n`, where `q`'s is beyond the other two.
fn turning(p: &Profile, q: &Profile, n: &Profile, sign: f64, pot: &Potential) -> Option<Profile> {
    let whole = Piece::over(p, q, n);
    let (mut p, mut q, mut n) = (p.clone(), q.clone(), n.clone());
    for _ in 0..60 {
        let x = whole.part(&q);
        let (a, b) = (x - whole.part(&p), whole.part(&n) - x);
        if !(a > 0.0 && b > 0.0) {
            return None;
        }
        if a.max(b) < 1e-3 {
            break;
        }
        // the top of the parabola through the three, or a point in the longer side if that is no news
        let (u, v) = (q.centre() - p.centre(), q.centre() - n.centre());
        let mut d = 0.5 * (b * b * u - a * a * v) / (b * u + a * v);
        if !(d > -0.9 * a && d < 0.9 * b) || d.abs() < 1e-2 * a.max(b) {
            d = if a > b { -0.3 * a } else { 0.3 * b };
        }
        let (from, to) = if d < 0.0 { (&p, &q) } else { (&q, &n) };
        let s = Piece { from, to, by: whole.by }.star(if d < 0.0 { 1.0 + d / a } else { d / b }, pot)?;
        let better = sign * (s.centre() - q.centre()) > 0.0;
        match (d < 0.0, better) {
            (true, true) => (n, q) = (q, s),
            (true, false) => p = s,
            (false, true) => (p, q) = (q, s),
            (false, false) => n = s,
        }
    }
    Some(q)
}

/// The stars of central amplitude `a_ctr`, in the order in which the family reaches them from small amplitudes on; at most `most` of them.
/// Several can exist: with a thin wall the central amplitude first rises, falls and rises again while the star grows. Where it passes `a_ctr` there is one;
/// where it turns between two steps, the turning star is found, and tells whether `a_ctr` was passed there and back. What cannot be decided is an error.
pub(super) fn stars(pot: &Potential, a_ctr: f64, o: &SolveOptions, most: usize) -> Result<Vec<Profile>, String> {
    if let Potential::SelfInteracting { lambda } = *pot {
        return from_weaker(lambda, a_ctr, o).map(|p| vec![p]);
    }
    let coarse = SolveOptions { dr: COARSE, r_max: o.r_max };
    let mut a = a_ctr;
    let mut start = None;
    for _ in 0..200 {
        a *= 0.95;
        if let Some((p, reached)) = from_shooting(pot, a, &coarse) {
            if reached < super::REACHED {
                start = p.with_centre(a, COARSE, pot);
                if start.is_some() {
                    break;
                }
            }
        }
    }
    let Some((mut q, _)) = start else {
        return Err("no star was found: shooting does not reach the field's tail for this star or a weaker one (a very weak star needs a larger r_max)".into());
    };
    // a second star a little below it gives the direction
    let Some((mut p, _)) = q.with_centre(0.99 * q.centre(), COARSE, pot) else {
        return Err("the family of stars could not be followed".into());
    };
    let mut found = Vec::new();
    // the family is followed in the logarithms of central amplitude, half radius and frequency, each step named by one that changes much
    let mut length: f64 = 0.02;
    let mut before: Option<Profile> = None;
    for _ in 0..3000 {
        if (p.centre() < a_ctr) != (q.centre() < a_ctr) {
            found.push(Piece::new(&p, &q).crossing(a_ctr, o, pot)?);
        } else if let Some(b) = &before {
            // a turn at p towards the amplitude asked for, which none of the three reaches
            let sign = (a_ctr - p.centre()).signum();
            let (u, v) = (sign * (p.centre() - b.centre()), sign * (p.centre() - q.centre()));
            // on a parabola through the three the turning star lies beyond p by less than the larger difference times a quarter of the steps' ratio, or of 1
            let whole = Piece::over(b, &p, &q);
            let x = whole.part(&p);
            let ratio = if whole.holds(&p) { (x / (1.0 - x)).max((1.0 - x) / x) } else { 16.0 };
            if u >= 0.0 && v >= 0.0 && sign * (a_ctr - p.centre()) < 4.0 * ratio * u.max(v) {
                let turn = turning(b, &p, &q, sign, pot).ok_or("the family of stars could not be followed through a turning point. Try another central amplitude")?;
                let past = sign * (turn.centre() - a_ctr) / a_ctr;
                if past.abs() < TURNING {
                    return Err(format!("this central amplitude is within {TURNING:.0e} of {:.8}, where the family of stars turns: whether there are two stars or none cannot be told. Try another central amplitude", turn.centre()));
                }
                if past > 0.0 {
                    found.push(Piece::new(b, &turn).crossing(a_ctr, o, pot)?);
                    found.push(Piece::new(&turn, &q).crossing(a_ctr, o, pot)?);
                }
            }
        }
        if found.len() >= most {
            found.truncate(most);
            return Ok(found);
        }
        if q.centre() > 1.2 * a_ctr {
            break;
        }
        let (from, to) = (p.place(), q.place());
        let go: [f64; 3] = std::array::from_fn(|i| to[i] - from[i]);
        let norm = |d: &[f64; 3]| d.iter().map(|v| v * v).sum::<f64>().sqrt();
        let size = norm(&go);
        if size == 0.0 {
            return Err("the family of stars could not be followed".into());
        }
        let next = loop {
            let seed = q.beyond(&p, length / size);
            let r = seed.half_radius();
            let next = if go[2].abs() > go[0].abs().max(go[1].abs()) {
                seed.solved(|_| Name::Frequency(seed.nodes[0][4]), COARSE, pot)
            } else if go[0].abs() > 0.3 * go[1].abs() || r < 10.0 * SEGMENT {
                seed.with_centre(seed.centre(), COARSE, pot)
            } else {
                let name = |p: &Profile| {
                    let k = ((r / p.h).round() as usize).min(p.nodes.len() - 2);
                    Name::At(k, seed.at(k as f64 * p.h)[2])
                };
                seed.solved(name, COARSE, pot)
            };
            // it must go on in about the same direction, and not far: else it is another part of the family
            let near = |(s, _): &(Profile, usize)| {
                let place = s.place();
                let d: [f64; 3] = std::array::from_fn(|i| place[i] - to[i]);
                let along: f64 = (0..3).map(|i| d[i] * go[i]).sum();
                norm(&d) < 1.5 * length + SEGMENT / r && along > 0.7 * norm(&d) * size
            };
            if let Some(n) = next.filter(near) {
                break n;
            }
            length *= 0.5;
            if length < 1e-5 {
                let so_far = if found.is_empty() { String::new() } else { format!(" ({} with the one asked for were found before)", found.len()) };
                return Err(format!("the family of stars could be followed only to a central amplitude of {:.6}{so_far}. Try another central amplitude", q.centre()));
            }
        };
        if next.1 <= 6 {
            length = (1.5 * length).min(0.15);
        } else if next.1 > 8 {
            length *= 0.7;
        }
        before = Some(std::mem::replace(&mut p, std::mem::replace(&mut q, next.0)));
    }
    if found.is_empty() {
        return Err("the family of stars does not reach this central amplitude".into());
    }
    Ok(found)
}

/// The star with this inner profile (Φ(0) = 0, step `dr`), solved again by relaxation with the step `check`.
pub(super) fn again(pot: &Potential, w: f64, inner: &[[f64; 5]], dr: f64, check: f64) -> Option<Profile> {
    let steps = ((SEGMENT / dr).round() as usize).max(1);
    let nodes: Vec<Node> = inner.iter().step_by(steps).map(|y| [y[0], y[1], y[2], y[3], w * w]).collect();
    if nodes.len() < 5 {
        return None;
    }
    let a = nodes[0][2];
    Profile { h: steps as f64 * dr, steps, nodes }.with_centre(a, check, pot).map(|(p, _)| p)
}
