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
