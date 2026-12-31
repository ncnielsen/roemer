//! A star's equation of state as a run file names it, and the equation of state made of it. The run file's reader fills the types
//! ([`crate::run::runfile`], where they have their public names too).

use super::tabulated::load;
use super::{Eos, Hybrid, PiecewisePolytrope, Tabulated};
use std::path::Path;

/// A star's equation of state other than the single polytrope: `[fluid.eos] name = "sly"` (built in,
/// [`super::builtin_names`]) or `[fluid.eos] kind = "piecewise", k0 = …, gammas = […], densities = […]` (explicit
/// pieces, G = c = M_sun = 1), with the thermal index `[fluid.eos] gamma_th` (default 1.75). Left out (or
/// `eos = "polytrope"`): the polytrope
/// p = K ρ^Γ evolved as a Γ-law ideal gas.
///
/// A tabulated nuclear EOS is given in its own section, `[fluid.eos]` with `kind = "tabulated"`
/// ([`TableSpec`]); it is then this spec with the name "tabulated".
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct EosSpec {
    /// A built-in name, or empty for explicit pieces, or "tabulated" (then `table` is set).
    pub name: String,
    pub k0: f64,
    pub gammas: Vec<f64>,
    pub densities: Vec<f64>,
    pub gamma_th: f64,
    pub table: Option<TableSpec>,
}

/// `[fluid.eos]` with `kind = "tabulated"`: a stellarcollapse.org table ([`super::tabulated`]).
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct TableSpec {
    /// The HDF5 file (relative to where nr-run runs).
    pub path: String,
    /// The temperature of the cold, β-equilibrated slice of the initial data, MeV (default 0.01, as Wen et al. 2026).
    pub cold_temperature: f64,
    /// The atmosphere's temperature, MeV (default 0.01).
    pub atm_temperature: f64,
    /// The atmosphere's Y_e; None: β-equilibrium of the cold slice at the floor density.
    pub atm_ye: Option<f64>,
}

impl EosSpec {
    /// The table's file is on this computer (true without a table).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn is_here(&self) -> bool {
        self.table.as_ref().is_none_or(|t| Path::new(&t.path).exists())
    }

    /// The fluid's equation of state (a table is read once per program run and kept). An error is a
    /// [`crate::Error::Eos`].
    pub fn build(&self) -> crate::Result<Eos> {
        self.build_s().map_err(crate::Error::eos)
    }

    fn build_s(&self) -> Result<Eos, String> {
        if let Some(t) = &self.table {
            let table = load(Path::new(&t.path), t.cold_temperature)?;
            return Ok(Eos::Tabulated(Tabulated::new(table, t.atm_temperature, t.atm_ye.unwrap_or(-1.0))));
        }
        let cold = if self.name.is_empty() { PiecewisePolytrope::new(self.k0, &self.gammas, &self.densities)? } else { PiecewisePolytrope::builtin(&self.name)? };
        Ok(Eos::Hybrid(Hybrid { cold, gamma_th: self.gamma_th }))
    }
}
