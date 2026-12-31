//! What a run says of its holes and stars before the first step: the mass asked for, the mass obtained, how it was
//! obtained, and an error estimate where the method gives one.
//!
//! | `[initial_data] kind` | asked for | obtained |
//! |---|---|---|
//! | `punctures`, `xcts` with black holes | the bare mass m_i of the run file | the mass of the hole's own end, M_i = m_i (1 + u_i + Σ_j m_j / 2d_ij) |
//! | `tov`, `stars`, `xcts` with a star | the rest mass of the star's TOV solution | the rest mass of the star on the grid |
//! | `lorene`, `fuka` | the rest masses of the data set | the rest mass on the grid |
//! | `fuka_hole` | `mass`, if given | the Christodoulou mass of the data set |
//! | `kerr_schild` | the mass of the solution | the same |
//! | `boson_star`, `proca_star` | (a central value or a frequency) | the ADM mass of the solved star, alone |
//!
//! A deviation is given only where both are the same quantity ([`Mass::deviation`]). The bare mass of a puncture is a
//! parameter and not a mass anyone measures, so M_i stands beside it without a judgement.

use crate::hydro::fluid3d::Tov;
use crate::hydro::fluid_tree::stars::MovingStar;
use crate::initial_data::punctures::BowenYork;

/// A quantity and its value.
pub type Named = (&'static str, f64);

pub const BARE: &str = "bare mass";
pub const OWN_END: &str = "mass of its own end";
pub const ADM: &str = "ADM mass";
pub const OF_SOLUTION: &str = "mass";
pub const REST: &str = "rest mass";
pub const CHRISTODOULOU: &str = "Christodoulou mass";

/// How far, relative, a star's rest mass on the grid may lie from the one asked for without a warning
/// ([`Mass::warning`]). Exactly this far gives none.
pub const STAR_WITHIN: f64 = 0.01;

/// The solver of stars that were added together.
const SUPERPOSED: &str = "TOV solutions superposed, constraints not solved";

/// One hole or star (or all of them together).
#[derive(Clone, Debug, PartialEq)]
pub struct Mass {
    /// `black hole 1`, `star 2`, `both stars`.
    pub body: String,
    /// None: the run file asks for no mass.
    pub asked: Option<Named>,
    pub obtained: Named,
    pub solver: String,
    /// None: the method gives none.
    pub error: Option<String>,
}

impl Mass {
    /// (obtained − asked) / asked, where the two are the same quantity.
    pub fn deviation(&self) -> Option<f64> {
        self.asked.filter(|a| a.0 == self.obtained.0 && a.1 != 0.0).map(|a| self.obtained.1 / a.1 - 1.0)
    }

    /// The line of the log.
    pub fn line(&self) -> String {
        let (what, m) = self.obtained;
        let masses = match (self.asked, self.deviation()) {
            (Some((_, a)), Some(d)) => format!("{what} asked for {a:.6}, obtained {m:.6} ({:+.4} %)", 100.0 * d),
            (Some((of, a)), None) => format!("{of} asked for {a:.6}, {what} obtained {m:.6}"),
            (None, _) => format!("no mass asked for, {what} obtained {m:.6}"),
        };
        format!("{}: {masses}; {}; error estimate: {}", self.body, self.solver, self.error.as_deref().unwrap_or("none"))
    }

    /// The warning of a star whose rest mass lies further than [`STAR_WITHIN`] from the one asked for, with the reason
    /// if it is known. Holes have none.
    pub fn warning(&self) -> Option<String> {
        let ((what, asked), obtained) = (self.asked?, self.obtained.1);
        // (a limit met exactly is not passed by the rounding of the quotient)
        let d = self.deviation().filter(|d| what == REST && d.abs() > STAR_WITHIN * (1.0 + 1e-12))?;
        let why = if self.solver == SUPERPOSED { ". The likely reason: the stars were added together, not solved as a pair" } else { "" };
        Some(format!("warning: {}: {what} obtained {obtained:.6} where {asked:.6} was asked for: {:+.4} %, more than {} %{why}", self.body, 100.0 * d, 100.0 * STAR_WITHIN))
    }
}

fn distance(a: [f64; 3], b: [f64; 3]) -> f64 {
    (0..3).map(|c| (a[c] - b[c]).powi(2)).sum::<f64>().sqrt()
}

/// The holes of puncture data, u the regular part of ψ at each: M_i = m_i (1 + u_i + Σ_{j≠i} m_j / 2d_ij), from
/// ψ at r_i → 0 seen from the hole's other end (Brandt & Brügmann 1997).
pub(crate) fn punctures(holes: &[BowenYork], u: &[f64], solver: &str, error: Option<String>) -> Vec<Mass> {
    let own_end = |i: usize| {
        let others: f64 = holes.iter().enumerate().filter(|&(j, _)| j != i).map(|(_, q)| q.mass / (2.0 * distance(holes[i].position, q.position))).sum();
        holes[i].mass * (1.0 + u[i] + others)
    };
    (0..holes.len())
        .map(|i| Mass { body: format!("black hole {}", i + 1), asked: Some((BARE, holes[i].mass)), obtained: (OWN_END, own_end(i)), solver: solver.to_string(), error: error.clone() })
        .collect()
}

/// The part of the grid counted as a star's: within this many of its isotropic radii of its centre, without the
/// atmosphere beyond.
const STAR_REACH: f64 = 1.2;

/// A TOV star against its rest mass on the grid.
fn star(body: String, tov: &Tov, on_grid: f64, solver: String) -> Mass {
    Mass { body, asked: Some((REST, tov.rest_mass)), obtained: (REST, on_grid), solver, error: None }
}

/// The one star of a run on one level; `solved`: how its spacetime was solved, if it was (`xcts`).
pub(crate) fn star_on_one_level(tov: &Tov, fluid: &crate::hydro::fluid3d::Fluid3d, solved: Option<String>) -> Mass {
    let on_grid = fluid.rest_mass() - fluid.rest_mass_outside(STAR_REACH * tov.radius_isotropic);
    star("star 1".into(), tov, on_grid, solved.unwrap_or_else(|| "TOV solution put on the grid".into()))
}

/// The stars of a run on refined levels.
pub(crate) fn stars(stars: &[MovingStar], ft: &crate::hydro::fluid_tree::FluidTree) -> Vec<Mass> {
    let how = if stars.len() == 1 { "TOV solution put on the grid" } else { SUPERPOSED };
    (0..stars.len())
        .map(|i| {
            let on_grid = ft.composite_sum(|f, q, vol| {
                let x = f.centre_of(q);
                let d = distance(x, stars[i].position);
                let nearest = stars.iter().enumerate().all(|(j, s)| j == i || d < distance(x, s.position));
                if nearest && d <= STAR_REACH * stars[i].tov.radius_isotropic { f.u[q][0] * vol } else { 0.0 }
            });
            star(format!("star {}", i + 1), &stars[i].tov, on_grid, how.to_string())
        })
        .collect()
}

/// A hole of a formulation that starts from the exact solution (`formulation = "gh"` or `"sgb"`).
pub(crate) fn kerr_schild(hole: &crate::spacetime::gh::data::KerrSchild) -> Mass {
    Mass { body: "black hole 1".into(), asked: Some((OF_SOLUTION, hole.mass)), obtained: (OF_SOLUTION, hole.mass), solver: "Kerr–Schild solution, exact".into(), error: Some("rounding only".into()) }
}

/// The two stars of an imported data set together: which is which on the grid is not known without their centres.
pub(crate) fn imported(d: &crate::initial_data::lorene::LoreneData, on_grid: f64) -> Mass {
    Mass { body: "both stars".into(), asked: Some((REST, d.info.baryon_masses.iter().sum())), obtained: (REST, on_grid), solver: "imported data evaluated at the grid's points".into(), error: None }
}

/// All the rest mass that an extension's data put on the grid.
pub(crate) fn asked(on_grid: f64) -> Mass {
    Mass { body: "all stars".into(), asked: None, obtained: (REST, on_grid), solver: "initial data evaluated at the grid's points".into(), error: None }
}

/// The bodies of the registry's initial data: solved or read once more here, for [`crate::run::registry::InitialData`]
/// hands over fields only.
pub(crate) fn registered(data: &dyn crate::run::registry::InitialData) -> crate::Result<Vec<Mass>> {
    let Some(any) = data.as_any() else { return Ok(Vec::new()) };
    let solved = |i: usize, m: f64, solver: String, error: Option<String>| Mass { body: format!("star {}", i + 1), asked: None, obtained: (ADM, m), solver, error };
    if let Some(b) = any.downcast_ref::<crate::initial_data::boson_star::BosonStarSpec>() {
        let alone = if b.stars.len() == 1 { "" } else { ", superposed" };
        return Ok(b
            .data()?
            .stars
            .iter()
            .enumerate()
            .map(|(i, s)| solved(i, s.star.mass, format!("boson star of central amplitude {} solved{alone}", s.star.a_ctr), Some("below 1e-5 (relative; solved again with twice the step)".into())))
            .collect());
    }
    if let Some(p) = any.downcast_ref::<crate::fields::proca::star::ProcaStarSpec>() {
        let alone = if p.stars.len() == 1 { "" } else { ", superposed" };
        return Ok(p.data()?.stars.iter().enumerate().map(|(i, s)| solved(i, s.star.mass, format!("Proca star of frequency {:.6} solved{alone}", s.star.omega), None)).collect());
    }
    if let Some(h) = any.downcast_ref::<crate::initial_data::fuka_hole::HoleSpec>() {
        let m = crate::initial_data::fuka_hole::HoleData::load(h)?.mass();
        return Ok(vec![Mass { body: "black hole 1".into(), asked: h.mass.map(|m| (CHRISTODOULOU, m)), obtained: (CHRISTODOULOU, m), solver: "imported data evaluated at the grid's points".into(), error: None }]);
    }
    Ok(Vec::new())
}

#[cfg(test)]
#[path = "masses_tests.rs"]
mod tests;
