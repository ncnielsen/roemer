//! Checks shared by the readers of run files: this one ([`super::parse`]), the generalized harmonic one
//! ([`crate::spacetime::gh::runfile`]) and the scalar–Gauss–Bonnet one ([`crate::spacetime::sgb::runfile`]). Each message
//! names the key, its value and what is allowed.

use super::vec3;

/// The largest `courant` of the generalized harmonic and scalar–Gauss–Bonnet formulations: a gauge wave ran 600 steps
/// with 0.75 and stopped with values that are not finite after 28 steps with 0.8 (dissipation 0.1; the usual value is
/// 0.25).
pub(crate) const COURANT_MAX_GH: f64 = 0.75;

/// `[evolution] t_end`: a positive time.
pub(crate) fn t_end(v: f64) -> Result<f64, String> {
    if v > 0.0 && v.is_finite() { Ok(v) } else { Err(format!("[evolution] t_end = {v}: the run must end at a positive time")) }
}

/// `[evolution] courant`: above 0, at most `max`.
pub(crate) fn courant(v: f64, max: f64) -> Result<f64, String> {
    if v > 0.0 && v <= max { Ok(v) } else { Err(format!("[evolution] courant = {v}: use 0 < courant ≤ {max}")) }
}

/// The dissipation above which the fourth-order Runge–Kutta step itself is unstable for the shortest wave.
pub(crate) fn unstable_dissipation(courant: f64) -> f64 {
    0.93 / courant
}

/// `[evolution] dissipation` of the generalized harmonic and scalar–Gauss–Bonnet formulations, whose strong couplings
/// need more than the 1 the other formulations allow: from 0 to where the time step is unstable.
pub(crate) fn dissipation_gh(v: f64, courant: f64) -> Result<f64, String> {
    let max = unstable_dissipation(courant);
    if (0.0..=max).contains(&v) {
        Ok(v)
    } else {
        Err(format!("[evolution] dissipation = {v}: use 0 ≤ dissipation ≤ {max:.2} (below 0 it amplifies the shortest waves; above 0.93/courant, here with courant = {courant}, the time step itself is unstable)"))
    }
}

/// An observer's `every`: a positive time (`what` names the observer in the message).
pub(crate) fn every(v: f64, what: &str) -> Result<f64, String> {
    if v > 0.0 && v.is_finite() { Ok(v) } else { Err(format!("{what}: every = {v}: the time between outputs must be positive")) }
}

/// A whole number from `min` to `max`, also when it is written `17.0`.
pub(crate) fn whole(v: f64, name: &str, k: &str, min: usize, max: usize) -> Result<usize, String> {
    if v.fract() == 0.0 && v >= min as f64 && v <= max as f64 { Ok(v as usize) } else { Err(format!("[{name}] {k} = {v}: use a whole number from {min} to {max}")) }
}

/// The bodies' positions in `list` (the `[[initial_data.<name>]]` tables): with two or more, each needs its own, and no
/// two may be the same, or the initial data would be singular or count one body twice.
pub(crate) fn bodies(list: &[toml::Value], name: &str) -> Result<(), String> {
    if list.len() < 2 {
        return Ok(());
    }
    let mut seen: Vec<[f64; 3]> = Vec::new();
    for (i, t) in list.iter().enumerate().filter_map(|(i, v)| Some((i, v.as_table()?))) {
        let sec = format!("initial_data.{name} {}", i + 1);
        if !t.contains_key("position") {
            return Err(format!("[[{sec}]] position is missing: with {} bodies each needs its own", list.len()));
        }
        let p = vec3(t, &sec, "position")?;
        if let Some(j) = seen.iter().position(|q| *q == p) {
            return Err(format!("[[{sec}]] position = {p:?}: the same as entry {}: two bodies cannot be at one place", j + 1));
        }
        seen.push(p);
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use crate::run::runfile::parse;

    fn file(id: &str, t_end: &str) -> String {
        format!("format = 3\n[grid]\nspacing = 0.5\npoints = 17\nlevels = 2\n[initial_data]\n{id}\n[evolution]\nt_end = {t_end}\n")
    }

    /// Two bodies at exactly the same position are refused, and a missing position with two or more bodies; one body
    /// without a position is at the origin.
    #[test]
    fn bodies_at_one_place_are_refused() {
        for (kind, table, keys) in [
            ("punctures", "puncture", "mass = 0.5"),
            ("xcts", "puncture", "mass = 0.5"),
            ("stars", "star", "rho_c = 1.28e-3"),
            ("boson_star", "star", "central_amplitude = 0.02"),
            ("proca_star", "star", "frequency = 0.9"),
        ] {
            let extra = if kind == "boson_star" { "potential = \"mini\"\n" } else { "" };
            let with = |positions: &[&str]| file(&format!("kind = \"{kind}\"\n{extra}{}", positions.iter().map(|p| format!("[[initial_data.{table}]]\n{keys}\n{p}\n")).collect::<String>()), "1.0");
            let (a, b, a_int) = ("position = [2.0, 0.0, 0.1]", "position = [-2.0, 0.0, 0.1]", "position = [2, 0, 0.1]");
            parse(&with(&[""])).unwrap_or_else(|e| panic!("{kind}, one body: {e}"));
            parse(&with(&[a, b])).unwrap_or_else(|e| panic!("{kind}, two places: {e}"));
            let e = parse(&with(&[b, a, a_int])).expect_err(kind).to_string();
            assert!(e.contains(&format!("[[initial_data.{table} 3]] position = [2.0, 0.0, 0.1]")) && e.contains("entry 2"), "{kind}: {e}");
            let e = parse(&with(&[a, ""])).expect_err(kind).to_string();
            assert!(e.contains(&format!("[[initial_data.{table} 2]] position is missing")), "{kind}: {e}");
        }
    }

    /// `roemer check` (the description) says where the run ends when `t_end` is not a whole number of steps, and is as
    /// before when it is.
    #[test]
    fn the_description_says_where_the_run_ends() {
        let describe = |t: &str| crate::run::runner::describe(&parse(&file("kind = \"flat\"", t)).unwrap());
        assert!(describe("1.0").contains("; t_end 1, dt 0.125; observers"), "{}", describe("1.0"));
        let d = describe("0.3");
        assert!(d.contains("; t_end 0.3, dt 0.125; the run ends at t = 0.25 (t_end = 0.3 is not a whole number of steps of 0.125); observers"), "{d}");
    }
}
