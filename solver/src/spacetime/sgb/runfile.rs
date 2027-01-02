//! Run files of scalar–Gauss–Bonnet gravity: `system = "scalar_gauss_bonnet"`.
//!
//! ```toml
//! format = 4
//! defaults = "0.17"
//! system = "scalar_gauss_bonnet"
//! [grid]
//! spacing = 3.2            # of level 1, the coarsest
//! points = 65              # per side of every box
//! levels = 6               # nested boxes about the origin, each with half the spacing
//! [initial_data]
//! kind = "kerr_schild"     # a black hole at rest at the origin; the scalar and its time derivative are zero
//! mass = 1.0
//! [scalar_gauss_bonnet]
//! lambda = 0.07            # β(φ) = λφ, λ of dimension length²
//! switch_off = [1.5, 1.9]  # the coupling falls to 0 between these Kerr–Schild radii, inside the horizon
//! # scalar_scheme = "upwind" # in place of switch_off: lopsided differences for the scalar, the coupling complete everywhere
//! [gauge]
//! a_tilde = 0.2            # the auxiliary metrics of the modified gauge
//! a_hat = 0.4
//! [evolution]
//! t_end = 100.0
//! [evolution.damping]
//! kappa = 1.0              # the constraint damping (default 1/mass)
//! [[excision]]
//! body = 1
//! radius = 1.1             # the excised sphere
//! [[observe]]
//! kind = "horizon"         # ⟨φ⟩, area, irreducible mass, angular momentum and mass of the apparent horizon
//! every = 1.0
//! [[observe]]
//! kind = "constraints"     # RMS of |C_a| on the finest box outside the horizon
//! every = 1.0
//! ```

use super::equations::MghParams;
use super::grid::ScalarScheme;
use crate::run::checkpoint::identity::Identity;
use crate::run::registry::keys::File;
use crate::run::runfile::{observers, root, ObserveSpec};
use crate::spacetime::gh::data::KerrSchild;
use crate::spacetime::gh::runfile::{device, evolution_numbers, excision, hole, Checkpoints};

/// A scalar–Gauss–Bonnet run file.
#[derive(Clone, Debug, PartialEq)]
pub struct SgbRunFile {
    pub spacing: f64,
    pub points: usize,
    pub levels: usize,
    pub hole: KerrSchild,
    pub t_end: f64,
    pub courant: f64,
    pub dissipation: f64,
    pub lambda: f64,
    pub params: MghParams,
    pub shift_term: bool,
    pub excision_radius: f64,
    pub scalar_scheme: ScalarScheme,
    /// The Kerr–Schild radii between which the coupling falls to zero; `None` with [`ScalarScheme::Upwind`]: it is complete down to the excised sphere.
    pub switch_off: Option<[f64; 2]>,
    pub device: String,
    pub observe: Vec<ObserveSpec>,
    pub checkpoint: Checkpoints,
    /// Its settings, as its checkpoints hold them.
    pub identity: Identity,
    /// The file with every default written out, for its output.
    pub full_text: String,
}

impl SgbRunFile {
    /// Where the run ends when `t_end` is not a whole number of steps ([`crate::run::clock::end_beside`]).
    pub fn ends_beside(&self) -> Option<String> {
        crate::run::clock::end_beside(self.t_end, 0.0, self.courant * self.spacing)
    }
}

/// Whether `text` is a scalar–Gauss–Bonnet run file.
pub fn is_sgb(text: &str) -> bool {
    crate::run::runfile::is_sgb(text)
}

/// Read a scalar–Gauss–Bonnet run file.
pub fn parse(text: &str) -> Result<SgbRunFile, String> {
    let root = root(text)?;
    let file = File::read(&root, std::path::Path::new(""), crate::run::registry::builtin::sgb())?;
    let [grid, theory, ga, ev] = ["grid", "scalar_gauss_bonnet", "gauge", "evolution"].map(|t| file.section(t));
    let Some(e) = excision(&file)? else {
        return Err("[[excision]] is missing (the singularity is on the grid)".into());
    };
    let hole = hole(&file.section("initial_data"))?;
    // (the equations have the damping with the other sign)
    let kappa = ev.sub_or_empty("damping").opt_num("kappa").map_or(-1.0 / hole.mass, |k| 0.0 - k);
    let params = MghParams { a_tilde: ga.num("a_tilde"), a_hat: ga.num("a_hat"), kappa, rho: 0.0 };
    let excision_radius = e.num("radius");
    let horizon = hole.mass + (hole.mass * hole.mass - hole.spin * hole.spin).sqrt();
    let scalar_scheme = if theory.word("scalar_scheme") == "upwind" { ScalarScheme::Upwind } else { ScalarScheme::Centred };
    // (the key belongs to the centred scheme: with the other one the table of keys has refused it)
    let switch_off = match scalar_scheme {
        ScalarScheme::Upwind => None,
        ScalarScheme::Centred => {
            let &[inner, outer] = theory.numbers("switch_off").as_slice() else {
                return Err("[scalar_gauss_bonnet] switch_off must hold two radii and nothing else, e.g. [1.5, 1.9]".into());
            };
            if !(0.0 < inner && inner < outer && outer < horizon) {
                return Err(format!("[scalar_gauss_bonnet] switch_off = [{inner}, {outer}]: two numbers with 0 < inner < outer < the horizon's radius {horizon:.4}: outside it the coupling must be complete"));
            }
            Some([inner, outer])
        }
    };
    if !(hole.spin.abs() < excision_radius && excision_radius < horizon) {
        return Err(format!("[[excision]] radius = {excision_radius}: it must lie between the ring singularity ({}) and the horizon ({horizon:.4})", hole.spin.abs()));
    }
    let levels = grid.int("levels");
    let observe = observers(&file);
    for o in observe.iter().filter(|o| o.kind == "fields") {
        super::run::fields::parse(o, levels)?;
    }
    let (t_end, courant, dissipation) = evolution_numbers(&ev)?;
    Ok(SgbRunFile {
        spacing: grid.num("spacing"),
        points: grid.int("points"),
        levels,
        hole,
        t_end,
        courant,
        dissipation,
        lambda: theory.num("lambda"),
        params,
        shift_term: ev.flag("shift_term"),
        excision_radius,
        scalar_scheme,
        switch_off,
        device: device(&file.section("device"), "scalar–Gauss–Bonnet runs")?,
        observe,
        checkpoint: Checkpoints::of(&file),
        identity: file.identity(),
        full_text: file.full_text(),
    })
}
