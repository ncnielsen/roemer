//! Branching a run from another run's checkpoint with changed numerics (`nr-run run --from CHECKPOINT FILE`,
//! [`super::RunOptions::branch_from`]).
//!
//! A checkpoint carries its run file's identity, the run file's `Debug` form. A branch is allowed when everything
//! that defines the state and its layout is the same: `[grid]`, `[initial_data]`, the formulation (`[gauge]
//! scheme`), `[evolution] cowling` and the fluid's ghost cells (2 for MC, 4 for the other reconstructions). The
//! numerics may differ: `[evolution]` dissipation, courant, t_end, device, fluid_* and atm_* keys, the gauge's
//! parameters, the observers. The comparison reads the identity's `Debug` form field by field, so checkpoints
//! written before branching existed (0.9) can be branched from.

use crate::runfile::{ObserveSpec, RunFile};

/// Split `s` at the commas at nesting depth 0 (outside brackets and strings).
fn split_top(s: &str) -> Vec<&str> {
    let (mut depth, mut in_str, mut esc, mut start) = (0i32, false, false, 0usize);
    let mut parts = Vec::new();
    for (i, ch) in s.char_indices() {
        if in_str {
            match (esc, ch) {
                (true, _) => esc = false,
                (false, '\\') => esc = true,
                (false, '"') => in_str = false,
                _ => {}
            }
            continue;
        }
        match ch {
            '"' => in_str = true,
            '{' | '[' | '(' => depth += 1,
            '}' | ']' | ')' => depth -= 1,
            ',' if depth == 0 => {
                parts.push(s[start..i].trim());
                start = i + 1;
            }
            _ => {}
        }
    }
    let last = s[start..].trim();
    if !last.is_empty() {
        parts.push(last);
    }
    parts
}

/// The fields of a `Debug` struct `Name { a: x, b: y }` as (name, value); None if `s` is not of that form.
pub(super) fn fields(s: &str) -> Option<Vec<(&str, &str)>> {
    let s = s.trim();
    let open = s.find('{')?;
    let body = s.strip_suffix('}')?[open + 1..].trim();
    split_top(body).into_iter().map(|f| f.split_once(':').map(|(k, v)| (k.trim(), v.trim()))).collect()
}

/// The elements of a `Debug` list `[a, b]`.
fn items(s: &str) -> Option<Vec<&str>> {
    Some(split_top(s.trim().strip_prefix('[')?.strip_suffix(']')?))
}

fn field<'a>(f: &[(&'a str, &'a str)], k: &str) -> Option<&'a str> {
    f.iter().find(|(n, _)| *n == k).map(|(_, v)| *v)
}

/// The names of the fields of two `Debug` structs that differ (all of them if either is not a struct).
fn differing(a: &str, b: &str) -> Vec<String> {
    match (fields(a), fields(b)) {
        (Some(fa), Some(fb)) => {
            let mut names: Vec<&str> = fa.iter().chain(&fb).map(|(n, _)| *n).collect();
            names.dedup();
            let mut seen = Vec::new();
            for n in names {
                if !seen.contains(&n.to_string()) && field(&fa, n) != field(&fb, n) {
                    seen.push(n.to_string());
                }
            }
            seen
        }
        _ => vec!["(the whole section)".into()],
    }
}

/// What a branch takes from the original run file.
#[derive(Debug)]
pub(super) struct Original {
    /// `[evolution] courant` of the original run: its time step is courant × spacing.
    pub courant: f64,
    /// Each of the original observers' `Debug` form, in order.
    pub observe: Vec<String>,
}

impl Original {
    /// Whether observer `i` of the branch is the original's observer `i`, unchanged.
    pub fn same_observer(&self, i: usize, o: &ObserveSpec) -> bool {
        self.observe.get(i).is_some_and(|s| *s == format!("{o:?}"))
    }

    /// The number of the original's tracer observers (each has a state in the checkpoint).
    pub fn tracer_observers(&self) -> usize {
        self.observe.iter().filter(|o| fields(o).and_then(|f| field(&f, "kind").map(|k| k == "\"tracers\"")).unwrap_or(false)).count()
    }
}

/// Check that `rf` may branch from a checkpoint whose run file's identity is `original` (see the module's
/// description); the error names the sections and keys that differ.
pub(super) fn check(original: &str, rf: &RunFile) -> Result<Original, String> {
    let bad = || "the checkpoint's run-file identity could not be read".to_string();
    let mine = format!("{rf:?}");
    let (fo, fm) = (fields(original).ok_or_else(bad)?, fields(&mine).ok_or_else(bad)?);
    let get = |f: &[(&str, &str)], k: &str| field(f, k).ok_or_else(bad).map(str::to_string);
    let mut problems = Vec::new();
    for (sec, key) in [("[grid]", "grid"), ("[initial_data]", "initial_data")] {
        let (a, b) = (get(&fo, key)?, get(&fm, key)?);
        if a != b {
            problems.push(format!("{sec} differs ({})", differing(&a, &b).join(", ")));
        }
    }
    let scheme = |g: &str| fields(g).and_then(|f| field(&f, "params").map(str::to_string)).and_then(|p| fields(&p).and_then(|f| field(&f, "scheme").map(str::to_string)));
    let (so, sm) = (scheme(&get(&fo, "gauge")?), scheme(&get(&fm, "gauge")?));
    if so != sm {
        problems.push(format!("[gauge] scheme differs ({} in the checkpoint, {} here)", so.unwrap_or_default(), sm.unwrap_or_default()));
    }
    let eo_s = get(&fo, "evolution")?;
    let eo = fields(&eo_s).ok_or_else(bad)?;
    let cowling = field(&eo, "cowling").ok_or_else(bad)?;
    if cowling != format!("{:?}", rf.evolution.cowling) {
        problems.push(format!("[evolution] cowling differs ({cowling} in the checkpoint): the spacetime is evolved in one and not in the other"));
    }
    // the fluid's ghost cells decide which cells are active: 2 for MC (the default), 4 for the others
    let ghost_o = match field(&eo, "fluid_scheme").and_then(fields).and_then(|f| field(&f, "reconstruction").map(str::to_string)) {
        Some(r) if r != format!("{:?}", crate::fluid_scheme::Reconstruction::Mc) => 4,
        _ => crate::fluid_scheme::FluidScheme::default().ghost(),
    };
    if ghost_o != rf.evolution.fluid_scheme.ghost() {
        problems.push(format!(
            "[evolution] fluid_reconstruction changes the fluid's ghost cells ({ghost_o} in the checkpoint, {} here): MC and the higher-order reconstructions (wenoz, ppm, mp5) cannot be exchanged",
            rf.evolution.fluid_scheme.ghost()
        ));
    }
    if !problems.is_empty() {
        return Err(format!(
            "cannot branch from this checkpoint: {}. Only the numerics may differ ([evolution] dissipation, courant, t_end, device, fluid_*, atm_*; the gauge's parameters; the observers)",
            problems.join("; ")
        ));
    }
    let courant = field(&eo, "courant").and_then(|v| v.parse::<f64>().ok()).ok_or_else(bad)?;
    let observe = items(&get(&fo, "observe")?).ok_or_else(bad)?.into_iter().map(str::to_string).collect();
    Ok(Original { courant, observe })
}

#[cfg(test)]
mod tests {
    use super::*;

    const BASE: &str = r#"
format = 2
[grid]
spacing = 1.0
points = 25
levels = 2
follow = 1
[initial_data]
kind = "tov"
rho_c = 1.28e-3
[evolution]
t_end = 1.5
[[observe]]
kind = "fluid"
every = 0.25
[[observe]]
kind = "tracers"
every = 0.5
count = 4
"#;

    fn rf(text: &str) -> RunFile {
        crate::runfile::parse(text).unwrap()
    }

    #[test]
    fn numerics_may_differ_layout_may_not() {
        let id = format!("{:?}", rf(BASE));
        let same = check(&id, &rf(BASE)).unwrap();
        assert_eq!(same.courant, 0.25);
        assert_eq!(same.observe.len(), 2);
        assert_eq!(same.tracer_observers(), 1);
        assert!(same.same_observer(0, &rf(BASE).observe[0]));
        let numerics = BASE.replace("t_end = 1.5", "t_end = 3.0\ndissipation = 0.3\ncourant = 0.2\nfluid_riemann = \"hllc\"\natm_threshold = 10.0").replace("[initial_data]", "[gauge]\neta = 0.5\nkappa1 = 0.05\n[initial_data]");
        let b = rf(&numerics);
        let o = check(&id, &b).unwrap();
        assert_eq!(o.courant, 0.25);
        let changed_obs = BASE.replace("every = 0.25", "every = 0.5");
        let o = check(&id, &rf(&changed_obs)).unwrap();
        assert!(!o.same_observer(0, &rf(&changed_obs).observe[0]) && o.same_observer(1, &rf(&changed_obs).observe[1]));
        let grid = check(&id, &rf(&BASE.replace("points = 25", "points = 29"))).unwrap_err();
        assert!(grid.contains("[grid] differs (points, chain_points)"), "{grid}");
        let data = check(&id, &rf(&BASE.replace("rho_c = 1.28e-3", "rho_c = 1.3e-3"))).unwrap_err();
        assert!(data.contains("[initial_data] differs"), "{data}");
        let cow = check(&id, &rf(&BASE.replace("t_end = 1.5", "t_end = 1.5\ncowling = true"))).unwrap_err();
        assert!(cow.contains("cowling"), "{cow}");
        let ghost = check(&id, &rf(&BASE.replace("t_end = 1.5", "t_end = 1.5\nfluid_reconstruction = \"wenoz\""))).unwrap_err();
        assert!(ghost.contains("ghost cells (2 in the checkpoint, 4 here)"), "{ghost}");
        // between higher-order reconstructions: allowed
        let w = format!("{:?}", rf(&BASE.replace("t_end = 1.5", "t_end = 1.5\nfluid_reconstruction = \"wenoz\"")));
        check(&w, &rf(&BASE.replace("t_end = 1.5", "t_end = 1.5\nfluid_reconstruction = \"ppm\""))).unwrap();
    }

    #[test]
    fn debug_forms_split_at_the_top_level() {
        let f = fields(r#"A { x: B { y: [1, 2], z: "a, \"b\" }" }, w: Some((1, 2)) }"#).unwrap();
        assert_eq!(f, [("x", r#"B { y: [1, 2], z: "a, \"b\" }" }"#), ("w", "Some((1, 2))")]);
        assert_eq!(items("[]").unwrap().len(), 0);
    }
}
