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
use crate::run::runfile::checks;
use crate::spacetime::gh::runfile::{boolean, check_keys, evolution_numbers, num, spacing, table, text, GhObserve, Table, LEVELS_MAX, POINTS_MAX};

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
    text.parse::<Table>().ok().and_then(|t| t.get("evolution").and_then(|e| e.get("formulation")).and_then(|f| f.as_str().map(|s| s == "sgb"))).unwrap_or(false)
}

/// Read a scalar–Gauss–Bonnet run file.
pub fn parse(text_in: &str) -> Result<SgbRunFile, String> {
    let root: Table = text_in.parse().map_err(|e| format!("not TOML: {e}"))?;
    check_keys(&root, "run file", &["format", "grid", "initial_data", "evolution", "excision", "device", "observe"])?;
    if root.get("format").and_then(|v| v.as_integer()) != Some(3) {
        return Err("a scalar–Gauss–Bonnet run file needs format = 3".into());
    }
    let grid = table(&root, "grid")?.ok_or("[grid] is missing")?;
    check_keys(grid, "grid", &["spacing", "points", "levels"])?;
    let spacing = spacing(grid)?;
    let points = checks::whole(num(grid, "grid", "points", None)?, "grid", "points", 13, POINTS_MAX)?;
    let levels = checks::whole(num(grid, "grid", "levels", Some(1.0))?, "grid", "levels", 1, LEVELS_MAX)?;
    if points % 4 != 1 {
        return Err(format!("[grid] points = {points}: use a number of the form 4k + 1 (13, 17, 21, …)"));
    }
    let id = table(&root, "initial_data")?.ok_or("[initial_data] is missing")?;
    check_keys(id, "initial_data", &["kind", "mass", "spin"])?;
    let kind = text(id, "initial_data", "kind", "")?;
    if kind != "kerr_schild" {
        return Err(format!("[initial_data] kind: '{kind}' (kerr_schild for formulation = \"sgb\")"));
    }
    let hole = KerrSchild { spin: num(id, "initial_data", "spin", Some(0.0))?, ..KerrSchild::schwarzschild(num(id, "initial_data", "mass", None)?) };
    if hole.mass.is_nan() || hole.mass <= 0.0 || hole.spin.is_nan() || hole.spin.abs() >= hole.mass {
        return Err(format!("[initial_data] mass = {}, spin = {}: kerr_schild needs mass > 0 and |spin| < mass", hole.mass, hole.spin));
    }
    let ev = table(&root, "evolution")?.ok_or("[evolution] is missing")?;
    check_keys(ev, "evolution", &["formulation", "t_end", "courant", "dissipation", "sgb"])?;
    let s = table(ev, "sgb")?.ok_or("[evolution.sgb] is missing (it holds lambda)")?;
    check_keys(s, "evolution.sgb", &["lambda", "a_tilde", "a_hat", "kappa", "shift_term"])?;
    let d = MghParams::default();
    let params = MghParams {
        a_tilde: num(s, "evolution.sgb", "a_tilde", Some(d.a_tilde))?,
        a_hat: num(s, "evolution.sgb", "a_hat", Some(d.a_hat))?,
        kappa: num(s, "evolution.sgb", "kappa", Some(-1.0 / hole.mass))?,
        rho: 0.0,
    };
    if params.kappa > 0.0 || params.a_tilde < 0.0 || params.a_hat < 0.0 {
        return Err(format!("[evolution.sgb] kappa = {}, a_tilde = {}, a_hat = {}: use kappa ≤ 0 (it damps the constraints), a_tilde ≥ 0 and a_hat ≥ 0", params.kappa, params.a_tilde, params.a_hat));
    }
    let e = table(&root, "excision")?.ok_or("[excision] is missing (the singularity is on the grid)")?;
    check_keys(e, "excision", &["radius", "switch_off"])?;
    let excision_radius = num(e, "excision", "radius", None)?;
    // (an entry that is not a number counts, so that the list is refused and the entry not dropped)
    let off: Vec<f64> = e.get("switch_off").and_then(|v| v.as_array()).map(|a| a.iter().map(|x| x.as_float().or(x.as_integer().map(|i| i as f64)).unwrap_or(f64::NAN)).collect()).unwrap_or_default();
    let horizon = hole.mass + (hole.mass * hole.mass - hole.spin * hole.spin).sqrt();
    let &[inner, outer] = off.as_slice() else {
        return Err("[excision] switch_off must hold two radii and nothing else, e.g. [1.5, 1.9]".into());
    };
    if !(0.0 < inner && inner < outer && outer < horizon) {
        return Err(format!("[excision] switch_off = [{inner}, {outer}]: two numbers with 0 < inner < outer < the horizon's radius {horizon:.4}: outside it the coupling must be complete"));
    }
    if !(hole.spin.abs() < excision_radius && excision_radius < horizon) {
        return Err(format!("[excision] radius = {excision_radius}: it must lie between the ring singularity ({}) and the horizon ({horizon:.4})", hole.spin.abs()));
    }
    let device = match table(&root, "device")? {
        None => "cpu".to_string(),
        Some(d) => {
            check_keys(d, "device", &["kind", "gpus", "block_points", "computers", "machine"])?;
            let kind = text(d, "device", "kind", "cpu")?;
            if let Some(e) = crate::run::cards::Cards::parse(Some(d), kind)?.refused_for("scalar–Gauss–Bonnet runs") {
                return Err(e);
            }
            match kind {
                k @ ("cpu" | "gpu") => k.to_string(),
                k => return Err(format!("[device] kind: '{k}' (cpu, gpu)")),
            }
        }
    };
    let (mut observe, mut fields) = (Vec::new(), Vec::new());
    if let Some(v) = root.get("observe") {
        for o in v.as_array().ok_or("[[observe]] must be an array of tables")? {
            let o = o.as_table().ok_or("[[observe]] must be an array of tables")?;
            let kind = text(o, "observe", "kind", "")?.to_string();
            if kind == "fields" {
                // planes or volumes for visualisations: the keys of every `fields` observer, checked by super::fields
                let every = checks::every(num(o, "observe", "every", None)?, "[[observe]] fields")?;
                let keys = o.iter().filter(|(k, _)| !["kind", "every"].contains(&k.as_str())).map(|(k, v)| (k.clone(), v.clone())).collect();
                let spec = crate::run::runfile::ObserveSpec { kind, every, keys };
                super::fields::parse(&spec, levels)?;
                fields.push(spec);
                continue;
            }
            check_keys(o, "observe", &["kind", "every"])?;
            if !["horizon", "constraint"].contains(&kind.as_str()) {
                return Err(format!("[[observe]] kind: '{kind}' (horizon, constraint, fields for formulation = \"sgb\")"));
            }
            if observe.iter().any(|p: &GhObserve| p.kind == kind) {
                return Err(format!("[[observe]] kind '{kind}' given twice"));
            }
            let every = checks::every(num(o, "observe", "every", None)?, &format!("[[observe]] {kind}"))?;
            observe.push(GhObserve { kind, every });
        }
    }
    let (t_end, courant, dissipation) = evolution_numbers(ev, 0.5)?;
    Ok(SgbRunFile {
        spacing,
        points,
        levels,
        hole,
        t_end,
        courant,
        dissipation,
        lambda: num(s, "evolution.sgb", "lambda", None)?,
        params,
        shift_term: boolean(s, "evolution.sgb", "shift_term", true)?,
        excision_radius,
        switch_off: [inner, outer],
        device,
        observe,
        fields,
    })
}
