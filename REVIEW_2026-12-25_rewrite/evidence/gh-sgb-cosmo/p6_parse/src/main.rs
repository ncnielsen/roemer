// P6: which unphysical excisions the two parsers accept.
use numerical_relativity::spacetime::{gh, sgb};
fn main() {
    let gh_file = |mass: &str, spin: &str, r: &str, extra: &str| format!("format = 3\n[grid]\nspacing = 0.4\npoints = 33\nlevels = 1\n[initial_data]\nkind = \"kerr_schild\"\nmass = {mass}\nspin = {spin}\n[evolution]\nformulation = \"gh\"\nt_end = 2.0\n[evolution.gh]\ngamma0 = 1.0\n[excision]\nradius = {r}\n{extra}[[observe]]\nkind = \"constraints\"\nevery = 1.0\n[[observe]]\nkind = \"horizon\"\nevery = 1.0\n");
    for (what, m, s, r, x) in [
        ("outside the horizon (2M)", "1.0", "0.0", "3.0", ""),
        ("outside the horizon, spin 0.9 (poles r = 1.436M)", "1.0", "0.9", "1.7", ""),
        ("ring singularity (radius a = 0.9) not excised", "1.0", "0.9", "0.5", ""),
        ("radius smaller than the spacing", "1.0", "0.0", "0.1", ""),
        ("larger than the box", "1.0", "0.0", "50.0", ""),
        ("from_horizon with buffer 0.99", "1.0", "0.0", "1.5", "from_horizon = true\nbuffer = 0.99\n"),
        ("no black hole at the excised place? (position outside the box is not checked)", "1.0", "0.0", "1.5", ""),
    ] {
        let t = gh_file(m, s, r, x);
        let a = gh::runfile::parse(&t);
        let b = a.as_ref().ok().map(|rf| gh::run::build(rf).map(|t| t.finite()));
        println!("GH  {what}: radius = {r}, spin = {s}: parse {} warnings {:?} build {:?}", if let Err(e) = &a { format!("refused: {e}") } else { "ACCEPTED".into() }, a.as_ref().map(|f| f.warnings()).unwrap_or_default(), b);
    }
    let sgb_file = |spin: &str, r: &str, so: &str, pts: &str, h: &str| format!("format = 3\n[grid]\nspacing = {h}\npoints = {pts}\nlevels = 1\n[initial_data]\nkind = \"kerr_schild\"\nmass = 1.0\nspin = {spin}\n[evolution]\nformulation = \"sgb\"\nt_end = 1.0\n[evolution.sgb]\nlambda = 0.05\n[excision]\nradius = {r}\nswitch_off = {so}\n[[observe]]\nkind = \"horizon\"\nevery = 1.0\n");
    for (what, s, r, so) in [
        ("outside the horizon", "0.0", "3.0", "[1.5, 1.9]"),
        ("ring not excised, spin 0.9", "0.9", "0.5", "[1.2, 1.4]"),
        ("excised surface where the coupling is fully on", "0.0", "1.9", "[0.1, 0.2]"),
        ("switch-off zone outside the horizon", "0.0", "1.1", "[1.5, 2.5]"),
        ("usual", "0.0", "1.1", "[1.5, 1.9]"),
    ] {
        let t = sgb_file(s, r, so, "33", "0.2");
        println!("sGB {what}: radius = {r}, spin = {s}, switch_off = {so}: {}", match sgb::runfile::parse(&t) { Err(e) => format!("refused: {e}"), Ok(_) => "ACCEPTED".into() });
    }
    // a wave of a periodic exact solution in a box with a radiative or fixed face
    for b in ["radiative", "fixed"] { for k in ["gauge_wave", "linear_wave"] {
        let t = format!("format = 3\n[grid]\nspacing = 0.05\npoints = 33\nboundary = \"{b}\"\n[initial_data]\nkind = \"{k}\"\namplitude = 0.01\n[evolution]\nformulation = \"gh\"\nt_end = 1.0\n");
        println!("GH {k} with boundary {b}: {}", match gh::runfile::parse(&t) { Err(e) => format!("refused: {e}"), Ok(f) => format!("ACCEPTED, warnings {:?}", f.warnings()) });
    } }
}
