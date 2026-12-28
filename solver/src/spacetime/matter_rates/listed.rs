//! A [`PointMatter`] as the list of its operations: what a grid and the kernels of a card keep of a model of a user's own.

use super::near::{Near, PointMatter};
use super::{Point, Slopes, Sources};
use crate::spacetime::oplist::{Lines, OpList, Rec};
use crate::spacetime::real::Real;
use crate::spacetime::z4c_rates::SOURCES;
use std::sync::Mutex;

/// The numbers of the spacetime among a list's inputs; after them each field, its first and its second derivatives.
const GEOMETRY: usize = 41;
/// Inputs for each field.
const PER_FIELD: usize = 10;

/// The operations of a model, with its parameters as constants. Two models are the same if these are.
pub struct Listed {
    lines: Lines,
    /// Of each field: its value far away and its speed.
    radiative: Vec<(f64, f64)>,
}

impl Listed {
    /// `m` written down. Equal lists are kept once, for as long as the program runs (some 10 kB each).
    pub fn of(m: &impl PointMatter) -> &'static Listed {
        let fields = m.field_names().len();
        let list = OpList::record(|| {
            let v = |i: usize| Rec::input(i);
            let point = Point { gamma: std::array::from_fn(v), alpha: v(6), beta: std::array::from_fn(|i| v(7 + i)), ktr: v(10) };
            let slopes = Slopes {
                dgamma: std::array::from_fn(|k| std::array::from_fn(|c| v(11 + 6 * k + c))),
                dalpha: std::array::from_fn(|k| v(29 + k)),
                dbeta: std::array::from_fn(|k| std::array::from_fn(|i| v(32 + 3 * k + i))),
            };
            let of = |f: usize| GEOMETRY + PER_FIELD * f;
            let own: Vec<Rec> = (0..fields).map(|f| v(of(f))).collect();
            let first: Vec<[Rec; 3]> = (0..fields).map(|f| std::array::from_fn(|k| v(of(f) + 1 + k))).collect();
            let second: Vec<[Rec; 6]> = (0..fields).map(|f| std::array::from_fn(|c| v(of(f) + 4 + c))).collect();
            let at = Near::new(&point, &slopes, &own, &first, &second);
            let s = m.stress_energy(&at);
            let mut out = [&[s.rho][..], &s.s_i, &s.s_ij, &[s.s]].concat();
            out.resize(SOURCES + fields, Rec::c(0.0));
            m.rates(&at, &mut out[SOURCES..]);
            out
        });
        Self { lines: list.lines(), radiative: (0..fields).map(|f| m.radiative(f)).collect() }.kept()
    }

    fn kept(self) -> &'static Listed {
        static KEPT: Mutex<Vec<&'static Listed>> = Mutex::new(Vec::new());
        let mut kept = KEPT.lock().unwrap_or_else(|e| e.into_inner());
        let line = self.line();
        if let Some(l) = kept.iter().find(|l| l.line() == line) {
            return l;
        }
        let l: &'static Listed = Box::leak(Box::new(self));
        kept.push(l);
        l
    }

    /// Number of fields.
    pub fn fields(&self) -> usize {
        self.radiative.len()
    }

    /// Field `f` far away: its value and its speed.
    pub fn radiative(&self, f: usize) -> (f64, f64) {
        self.radiative[f]
    }

    /// The sources of gravity and the rates of the fields; `second(f)` is ∂_a∂_b of field `f`.
    pub fn run<T: Real>(&self, f: &[T], df: &[[T; 3]], second: impl Fn(usize, usize) -> T, p: &Point<T>, d: &Slopes<T>) -> (Sources<T>, Vec<T>) {
        let v = self.lines.run(|i| match i {
            0..6 => p.gamma[i],
            6 => p.alpha,
            7..10 => p.beta[i - 7],
            10 => p.ktr,
            11..29 => d.dgamma[(i - 11) / 6][(i - 11) % 6],
            29..32 => d.dalpha[i - 29],
            32..GEOMETRY => d.dbeta[(i - 32) / 3][(i - 32) % 3],
            _ => match ((i - GEOMETRY) / PER_FIELD, (i - GEOMETRY) % PER_FIELD) {
                (of, 0) => f[of],
                (of, k @ 1..4) => df[of][k - 1],
                (of, c) => second(of, c - 4),
            },
        });
        (Sources::from_numbers(|k| v[k]), v[SOURCES..].to_vec())
    }

    /// In one line without spaces, for the text of a card's kernels.
    pub fn line(&self) -> String {
        let radiative: Vec<String> = self.radiative.iter().map(|(far, speed)| format!("{:x}:{:x}", far.to_bits(), speed.to_bits())).collect();
        format!("{};{}", radiative.join(","), self.lines.line())
    }

    /// From [`Self::line`].
    pub fn from_line(line: &str) -> Option<&'static Listed> {
        let (radiative, lines) = line.split_once(';')?;
        let number = |w| u64::from_str_radix(w, 16).ok().map(f64::from_bits);
        let radiative = radiative.split(',').filter(|w| !w.is_empty()).map(|w| w.split_once(':').and_then(|(a, b)| Some((number(a)?, number(b)?)))).collect::<Option<Vec<_>>>()?;
        let lines = Lines::from_line(lines)?;
        (lines.outputs() == SOURCES + radiative.len()).then(|| Self { lines, radiative }.kept())
    }
}
