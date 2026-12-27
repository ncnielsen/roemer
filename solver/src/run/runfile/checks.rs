//! Checks shared by the readers of run files that a key's row cannot hold, as they take several values together.

use crate::run::registry::keys::Keys;

/// `[evolution] dissipation` of the generalized harmonic and scalar–Gauss–Bonnet formulations, whose strong couplings
/// need more than the 1 the other formulations allow: up to where the fourth-order Runge–Kutta step itself is unstable for the shortest
/// wave.
pub(crate) fn dissipation_gh(v: f64, courant: f64) -> Result<f64, String> {
    let max = 0.93 / courant;
    if v <= max {
        Ok(v)
    } else {
        Err(format!("[evolution] dissipation = {v}: use 0 ≤ dissipation ≤ {max:.2} (above 0.93/courant, here with courant = {courant}, the time step itself is unstable)"))
    }
}

/// The bodies' positions in `list` (the `[[initial_data.<name>]]` tables): with two or more, each needs its own, and no
/// two may be the same, or the initial data would be singular or count one body twice.
pub(crate) fn bodies(list: &[Keys]) -> Result<(), String> {
    let mut seen: Vec<[f64; 3]> = Vec::new();
    for t in list {
        if list.len() > 1 && !t.given("position") {
            return Err(t.say(format!("position is missing: with {} bodies each needs its own", list.len())));
        }
        let p = t.vec3("position");
        if let Some(j) = seen.iter().position(|q| *q == p) {
            return Err(t.say(format!("position = {p:?}: the same as entry {}: two bodies cannot be at one place", j + 1)));
        }
        seen.push(p);
    }
    Ok(())
}

/// The velocities of the stars in `list`: below 0.9 of light's.
pub(crate) fn speeds(list: &[Keys]) -> Result<(), String> {
    for t in list {
        let v = t.vec3("velocity");
        if v.iter().map(|v| v * v).sum::<f64>() >= 0.81 {
            return Err(t.say(format!("velocity = {v:?}: use a speed below 0.9")));
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use crate::run::runfile::parse;

    fn file(system: &str, id: &str, t_end: &str) -> String {
        format!("format = 4\ndefaults = \"0.16\"\nsystem = \"{system}\"\n[grid]\nspacing = 0.5\npoints = 17\nlevels = 2\n[gauge]\neta = 2.0\n[evolution]\nt_end = {t_end}\n[evolution.damping]\nkappa1 = 0.02\n{id}\n")
    }

    /// Two bodies at exactly the same position are refused, and a missing position with two or more bodies.
    #[test]
    fn bodies_at_one_place_are_refused() {
        let fluid = "[fluid.eos]\nkind = \"gamma_law\"\ngamma = 2.0\n[fluid.atmosphere]\nrho_atm = 1e-10\n";
        for (system, kind, table, keys, more) in [
            ("vacuum", "punctures", "puncture", "bare_mass = 0.5", ""),
            ("vacuum", "xcts", "puncture", "bare_mass = 0.5", ""),
            ("fluid", "stars", "star", "rho_c = 1.28e-3\nk = 100.0", fluid),
            ("complex_scalar", "boson_star", "star", "central_amplitude = 0.02", "[complex_scalar]\npotential = \"mini\"\n"),
            ("proca", "proca_star", "star", "frequency = 0.9", ""),
        ] {
            let with = |positions: &[&str]| file(system, &format!("{more}[initial_data]\nkind = \"{kind}\"\n{}", positions.iter().map(|p| format!("[[initial_data.{table}]]\n{keys}\n{p}\n")).collect::<String>()), "1.0");
            let (a, b, a_int) = ("position = [2.0, 0.0, 0.1]", "position = [-2.0, 0.0, 0.1]", "position = [2, 0, 0.1]");
            parse(&with(&[a])).unwrap_or_else(|e| panic!("{kind}, one body: {e}"));
            parse(&with(&[a, b])).unwrap_or_else(|e| panic!("{kind}, two places: {e}"));
            let e = parse(&with(&[b, a, a_int])).expect_err(kind).to_string();
            assert!(e.contains(&format!("[[initial_data.{table} 3]] position = [2.0, 0.0, 0.1]")) && e.contains("entry 2"), "{kind}: {e}");
            let e = parse(&with(&[a, ""])).expect_err(kind).to_string();
            assert!(e.contains(&format!("[[initial_data.{table} 2]] position")), "{kind}: {e}");
        }
    }

    /// `roemer check` (the description) says where the run ends when `t_end` is not a whole number of steps, and is as
    /// before when it is.
    #[test]
    fn the_description_says_where_the_run_ends() {
        let describe = |t: &str| crate::run::runner::describe(&parse(&file("vacuum", "[initial_data]\nkind = \"flat\"", t)).unwrap());
        assert!(describe("1.0").contains("; t_end 1, dt 0.125; observers"), "{}", describe("1.0"));
        let d = describe("0.3");
        assert!(d.contains("; t_end 0.3, dt 0.125; the run ends at t = 0.25 (t_end = 0.3 is not a whole number of steps of 0.125); observers"), "{d}");
    }
}
