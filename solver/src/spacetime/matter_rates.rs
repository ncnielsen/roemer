//! The built-in field models written over [`Real`]: what matter is given at a point ([`Point`], [`Slopes`]) and which models there are
//! ([`Written`]).
//!
//! With `f64` they are the functions of `Matter`; with [`Rec`](super::oplist::Rec) they are part of the list of operations that
//! the spacetime's equations are ([`super::z4c_rates::interior`]), so that both use the same derivatives. A `Matter` that is
//! not among them, as a user's, is asked at each point, and gives its numbers to that list.

use super::real::Real;
use super::z4c::{sym6, Z_ALPHA, Z_BETA, Z_GT, Z_KHAT, Z_THETA};
pub(crate) use super::z4c_rates::Sources;
use complex_scalar::Potential;
use listed::Listed;

pub mod complex_scalar;
pub mod listed;
pub mod maxwell;
pub mod near;
pub mod proca;
pub mod scalar;

/// The spacetime at a point as matter sees it: γ_ij, α, β^i, K.
#[derive(Clone, Copy)]
pub struct Point<T> {
    pub gamma: [T; 6],
    pub alpha: T,
    pub beta: [T; 3],
    pub ktr: T,
}

/// Its first derivatives: ∂_k γ_ij, ∂_k α, ∂_k β^i.
#[derive(Clone, Copy)]
pub struct Slopes<T> {
    pub dgamma: [[T; 6]; 3],
    pub dalpha: [T; 3],
    pub dbeta: [[T; 3]; 3],
}

/// Both from the conformal variables: `u(f)` is field f of the spacetime, `d(k, f)` its derivative along k, `chi` the χ that matter is to see.
/// γ_ij = γ̃_ij/χ, ∂_kγ_ij = ∂_kγ̃_ij/χ − γ̃_ij ∂_kχ/χ².
pub fn seen_by_matter<T: Real>(u: impl Fn(usize) -> T, d: impl Fn(usize, usize) -> T, chi: T) -> (Point<T>, Slopes<T>) {
    let point = Point {
        gamma: std::array::from_fn(|c| u(Z_GT + c) / chi),
        alpha: u(Z_ALPHA),
        beta: std::array::from_fn(|i| u(Z_BETA + i)),
        ktr: u(Z_KHAT) + T::c(2.0) * u(Z_THETA),
    };
    let slopes = Slopes {
        dgamma: std::array::from_fn(|k| {
            let dchi = d(k, super::z4c::Z_CHI);
            std::array::from_fn(|c| d(k, Z_GT + c) / chi - u(Z_GT + c) * dchi / (chi * chi))
        }),
        dalpha: std::array::from_fn(|k| d(k, Z_ALPHA)),
        dbeta: std::array::from_fn(|k| std::array::from_fn(|i| d(k, Z_BETA + i))),
    };
    (point, slopes)
}

/// ∂_k γ^ij and ∂_k √γ, from γ^ij, √γ and ∂_k γ_ij.
pub fn inverse_metric_slopes<T: Real>(gi: &[T; 6], sqrtg: T, dgamma: &[[T; 6]; 3]) -> ([[T; 6]; 3], [T; 3]) {
    let zero = T::c(0.0);
    let mut dgi = [[zero; 6]; 3];
    let mut dsq = [zero; 3];
    for k in 0..3 {
        for a in 0..3 {
            for b in a..3 {
                let mut v = zero;
                for c in 0..3 {
                    for e in 0..3 {
                        v -= gi[sym6(a, c)] * dgamma[k][sym6(c, e)] * gi[sym6(e, b)];
                    }
                }
                dgi[k][sym6(a, b)] = v;
            }
        }
        let mut tr = zero;
        for a in 0..3 {
            for b in 0..3 {
                tr += gi[sym6(a, b)] * dgamma[k][sym6(a, b)];
            }
        }
        dsq[k] = T::c(0.5) * sqrtg * tr;
    }
    (dgi, dsq)
}

/// So begins the line of a list ([`Written::line`]).
const LISTED: &str = "listed";

/// A model whose operations are known: a built-in one with its parameters, or the list of one of a user's own.
#[derive(Clone, Copy)]
pub enum Written {
    Maxwell,
    MaxwellCleaning { kappa: f64 },
    ScalarField,
    ComplexScalarField(Potential),
    ProcaField { mu: f64, kappa: f64 },
    /// A [`near::PointMatter`].
    Listed(&'static Listed),
}

impl std::fmt::Debug for Written {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let (name, [a, b]) = self.key();
        write!(f, "{name} ({}, {})", f64::from_bits(a), f64::from_bits(b))
    }
}

/// The same model with the same parameters, bit for bit.
impl PartialEq for Written {
    fn eq(&self, o: &Self) -> bool {
        match (self, o) {
            // equal lists are kept once
            (Self::Listed(a), Self::Listed(b)) => std::ptr::eq(*a, *b),
            _ => self.key() == o.key(),
        }
    }
}

impl Written {
    fn key(&self) -> (&'static str, [u64; 2]) {
        let (name, a, b) = match *self {
            Self::Maxwell => ("maxwell", 0.0, 0.0),
            Self::MaxwellCleaning { kappa } => ("maxwell-cleaning", kappa, 0.0),
            Self::ScalarField => ("scalar-field", 0.0, 0.0),
            Self::ComplexScalarField(Potential::Mini) => ("complex-scalar-mini", 0.0, 0.0),
            Self::ComplexScalarField(Potential::SelfInteracting { lambda }) => ("complex-scalar-self-interacting", lambda, 0.0),
            Self::ComplexScalarField(Potential::Solitonic { sigma0 }) => ("complex-scalar-solitonic", sigma0, 0.0),
            Self::ProcaField { mu, kappa } => ("proca-field", mu, kappa),
            Self::Listed(_) => (LISTED, 0.0, 0.0),
        };
        (name, [a.to_bits(), b.to_bits()])
    }

    /// Whether a card's kernels are printed with this model in the spacetime's equations. The others keep their functions by hand: with a printed
    /// kernel a step was slower on at least one kind of card, or the compiler took too long, or (the scalar field) it was not timed.
    pub fn printed_on_cards(&self) -> bool {
        !matches!(self, Self::MaxwellCleaning { .. } | Self::ScalarField | Self::ComplexScalarField(_) | Self::ProcaField { .. })
    }

    /// Name and parameters in one line, for the text of a card's kernels.
    pub fn line(&self) -> String {
        if let Self::Listed(l) = self {
            return format!("{LISTED} {}", l.line());
        }
        let (name, [a, b]) = self.key();
        format!("{name} {a:016x} {b:016x}")
    }

    /// From [`Self::line`].
    pub fn from_line(line: &str) -> Option<Self> {
        let words: Vec<&str> = line.split_whitespace().collect();
        if let &[LISTED, list] = &words[..] {
            return Listed::from_line(list).map(Self::Listed);
        }
        let &[name, a, b] = &words[..] else { return None };
        let number = |w| u64::from_str_radix(w, 16).ok().map(f64::from_bits);
        let (a, b) = (number(a)?, number(b)?);
        [
            Self::Maxwell,
            Self::MaxwellCleaning { kappa: a },
            Self::ScalarField,
            Self::ComplexScalarField(Potential::Mini),
            Self::ComplexScalarField(Potential::SelfInteracting { lambda: a }),
            Self::ComplexScalarField(Potential::Solitonic { sigma0: a }),
            Self::ProcaField { mu: a, kappa: b },
        ]
        .into_iter()
        .find(|m| m.key().0 == name)
    }

    /// Number of its fields.
    pub fn fields(&self) -> usize {
        match self {
            Self::Maxwell => 6,
            Self::MaxwellCleaning { .. } => 8,
            Self::ScalarField => 5,
            Self::ComplexScalarField(_) => complex_scalar::CS_FIELDS,
            Self::ProcaField { .. } => proca::P_FIELDS,
            Self::Listed(l) => l.fields(),
        }
    }

    /// Whether an NVIDIA card computes it, an extension's, in a text of its own before the spacetime's: with Proca's 22 fields a step in one text takes 1.2
    /// times as long there. On an AMD card one text is the faster one, by 1.3 times, and takes 30 s to compile instead of 17; it is used there.
    pub fn apart_on_cards(&self) -> bool {
        // (the complex scalar, with 10 fields, is just quick enough in one text)
        matches!(self, Self::Listed(l) if l.fields() > 10)
    }

    /// ρ, S_i, S_ij and S of the fields `f`.
    pub fn stress_energy<T: Real>(&self, f: &[T], p: &Point<T>) -> Sources<T> {
        match self {
            Self::Maxwell | Self::MaxwellCleaning { .. } => {
                let (rho, s_i, s_ij, s) = maxwell::em_matter(&[f[0], f[1], f[2]], &[f[3], f[4], f[5]], &p.gamma);
                Sources { rho, s_i, s_ij, s }
            }
            Self::ScalarField => scalar::stress_energy(f, p),
            Self::ComplexScalarField(v) => complex_scalar::stress_energy(v, f, p),
            Self::ProcaField { mu, .. } => proca::stress_energy(*mu, f, p),
            Self::Listed(_) => unreachable!("asked with [`Self::sources_and_rates`]"),
        }
    }

    /// The rates of the fields `f` with the derivatives `df[field][k]`, to `out`.
    pub fn rates<T: Real>(&self, f: &[T], df: &[[T; 3]], p: &Point<T>, d: &Slopes<T>, out: &mut [T]) {
        match self {
            Self::Maxwell | Self::MaxwellCleaning { .. } => {
                let (e, b) = ([f[0], f[1], f[2]], [f[3], f[4], f[5]]);
                let of = |first: usize| std::array::from_fn(|k| std::array::from_fn(|i| df[first + i][k]));
                let md = maxwell::MaxwellDerivs { dgamma: d.dgamma, dalpha: d.dalpha, dbeta: d.dbeta, de: of(0), db: of(3) };
                let (edot, bdot) = maxwell::maxwell_rhs(&e, &b, &p.gamma, p.ktr, p.alpha, &p.beta, &[T::c(0.0); 3], &md);
                out[..3].copy_from_slice(&edot);
                out[3..6].copy_from_slice(&bdot);
                if let Self::MaxwellCleaning { kappa } = self {
                    let (ge, gb, psidot, phidot) = maxwell::cleaning_terms(&e, &b, f[6], f[7], &p.gamma, p.alpha, &p.beta, T::c(*kappa), &md, &df[6], &df[7]);
                    for i in 0..3 {
                        out[i] += ge[i];
                        out[3 + i] += gb[i];
                    }
                    out[6] = psidot;
                    out[7] = phidot;
                }
            }
            Self::ScalarField => scalar::rates(f, df, p, d, out),
            Self::ComplexScalarField(v) => complex_scalar::rates(v, f, df, p, d, out),
            Self::ProcaField { mu, kappa } => proca::rates(*mu, *kappa, f, df, p, d, out),
            Self::Listed(_) => unreachable!("asked with [`Self::sources_and_rates`]"),
        }
    }

    /// The sources of gravity and the rates of the fields `f`; `second(i, c)` is ∂_a∂_b of field i, (a, b) = `SYM6[c]`.
    pub fn sources_and_rates<T: Real>(&self, f: &[T], df: &[[T; 3]], second: impl Fn(usize, usize) -> T, p: &Point<T>, d: &Slopes<T>) -> (Sources<T>, Vec<T>) {
        if let Self::Listed(l) = self {
            return l.run(f, df, second, p, d);
        }
        let mut rates = vec![T::c(0.0); self.fields()];
        self.rates(f, df, p, d, &mut rates);
        (self.stress_energy(f, p), rates)
    }
}

#[cfg(test)]
mod tests;
