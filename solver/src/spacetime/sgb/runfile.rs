//! Run files of scalar–Gauss–Bonnet gravity: format 3 with `[evolution] formulation = "sgb"`.
//!
//! ```toml
//! format = 3
//! [grid]
//! spacing = 3.2            # level 0
//! points = 65              # per side of every box (n ≡ 1 mod 4)
//! levels = 6               # nested boxes about the origin, each with half the spacing
//! [initial_data]
//! kind = "kerr_schild"     # a black hole at rest at the origin; the scalar and its time derivative are zero
//! mass = 1.0
//! spin = 0.0               # along z
//! [evolution]
//! formulation = "sgb"
//! t_end = 100.0
//! courant = 0.25
//! dissipation = 0.5
//! [evolution.sgb]
//! lambda = 0.07            # β(φ) = λφ, λ of dimension length²
//! a_tilde = 0.2            # the auxiliary metrics of the modified gauge
//! a_hat = 0.4
//! kappa = -1.0             # constraint damping (default −1/mass)
//! shift_term = true        # crate::spacetime::gh::GhGrid::set_shift_term
//! [excision]
//! radius = 1.1             # the excised sphere
//! switch_off = [1.5, 1.9]  # the coupling falls to 0 between these Kerr–Schild radii, inside the horizon
//! [device]
//! kind = "cpu"             # or "gpu"
//! [[observe]]
//! kind = "horizon"         # ⟨φ⟩, area, irreducible mass, angular momentum and mass of the apparent horizon
//! every = 1.0
//! [[observe]]
//! kind = "constraint"      # RMS of |C_a| on the finest box outside the horizon
//! every = 1.0
//! ```

use super::equations::MghParams;
use crate::spacetime::gh::data::KerrSchild;
use crate::run::registry::keys::File;
use crate::spacetime::gh::runfile::{device, evolution_numbers, hole, root, GhObserve};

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
    /// The Kerr–Schild radii between which the coupling falls to zero.
    pub switch_off: [f64; 2],
    pub device: String,
    pub observe: Vec<GhObserve>,
    /// The `fields` observers (visualisations): their keys, in the order of the file ([`super::fields`]).
    pub fields: Vec<crate::run::runfile::ObserveSpec>,
}

impl SgbRunFile {
    /// Where the run ends when `t_end` is not a whole number of steps ([`crate::run::clock::end_beside`]).
    pub fn ends_beside(&self) -> Option<String> {
        crate::run::clock::end_beside(self.t_end, 0.0, self.courant * self.spacing)
    }
}

/// Whether `text` is a scalar–Gauss–Bonnet run file.
pub fn is_sgb(text: &str) -> bool {
    text.parse::<toml::Table>().ok().and_then(|t| t.get("evolution").and_then(|e| e.get("formulation")).and_then(|f| f.as_str().map(|s| s == "sgb"))).unwrap_or(false)
}

/// Read a scalar–Gauss–Bonnet run file.
pub fn parse(text_in: &str) -> Result<SgbRunFile, String> {
    let root = root(text_in)?;
    let file = File::read(&root, crate::run::registry::builtin::sgb())?;
    let [grid, ev, e] = ["grid", "evolution", "excision"].map(|t| file.section(t));
    if !root.contains_key("excision") {
        return Err("[excision] is missing (the singularity is on the grid)".into());
    }
    let hole = hole(&file.section("initial_data"))?;
    let s = ev.sub_or_empty("sgb");
    let params = MghParams { a_tilde: s.num("a_tilde"), a_hat: s.num("a_hat"), kappa: s.opt_num("kappa").unwrap_or(-1.0 / hole.mass), rho: 0.0 };
    let excision_radius = e.num("radius");
    let horizon = hole.mass + (hole.mass * hole.mass - hole.spin * hole.spin).sqrt();
    let &[inner, outer] = e.numbers("switch_off").as_slice() else {
        return Err("[excision] switch_off must hold two radii and nothing else, e.g. [1.5, 1.9]".into());
    };
    if !(0.0 < inner && inner < outer && outer < horizon) {
        return Err(format!("[excision] switch_off = [{inner}, {outer}]: two numbers with 0 < inner < outer < the horizon's radius {horizon:.4}: outside it the coupling must be complete"));
    }
    if !(hole.spin.abs() < excision_radius && excision_radius < horizon) {
        return Err(format!("[excision] radius = {excision_radius}: it must lie between the ring singularity ({}) and the horizon ({horizon:.4})", hole.spin.abs()));
    }
    let levels = grid.int("levels");
    let (mut observe, mut fields) = (Vec::new(), Vec::new());
    for o in file.observers() {
        let (kind, every) = (o.word("kind").to_string(), o.num("every"));
        if kind == "fields" {
            // planes or volumes for visualisations, of which there may be several
            let keys = o.table().iter().filter(|(k, _)| !["kind", "every"].contains(&k.as_str())).map(|(k, v)| (k.clone(), v.clone())).collect();
            let spec = crate::run::runfile::ObserveSpec { kind, every, keys };
            super::fields::parse(&spec, levels)?;
            fields.push(spec);
            continue;
        }
        if observe.iter().any(|p: &GhObserve| p.kind == kind) {
            return Err(format!("[[observe]] kind '{kind}' given twice"));
        }
        observe.push(GhObserve { kind, every });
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
        lambda: s.num("lambda"),
        params,
        shift_term: s.flag("shift_term"),
        excision_radius,
        switch_off: [inner, outer],
        device: device(&file.section("device"), "scalar–Gauss–Bonnet runs")?,
        observe,
        fields,
    })
}
