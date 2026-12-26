// P7: stop and resume of a GH run whose excised sphere really changes (radius unlike buffer x horizon radius, hole off the grid's points, boxes that follow).
use numerical_relativity::spacetime::{gh, sgb};
use numerical_relativity::run::output::RunOutput;
fn main() {
    let dir = std::path::PathBuf::from("<SCRATCH>/areas/gh-sgb-cosmo/p6_parse/out7");
    let _ = std::fs::remove_dir_all(&dir);
    let text = "format = 3\n[grid]\nspacing = 0.4\npoints = 33\nlevels = 2\nfollow = true\n[initial_data]\nkind = \"kerr_schild\"\nmass = 1.0\nspin = 0.3\nposition = [0.13, -0.07, 0.03]\nvelocity = [0.3, 0.0, 0.0]\n[evolution]\nformulation = \"gh\"\nt_end = 0.6\n[evolution.gh]\ngamma0 = 1.0\nmu_l = 0.1\nmu_s = 0.1\n[excision]\nradius = 1.1\nfrom_horizon = true\nbuffer = 0.75\n[[observe]]\nkind = \"constraints\"\nevery = 0.1\n[[observe]]\nkind = \"horizon\"\nevery = 0.2\n";
    let mut log = |_: &str| {};
    gh::run::run_until(text, "whole", &dir, &[], None, 1e9, None, &mut log).unwrap();
    for stop in [1usize, 3] {
        let name = format!("parts{stop}");
        gh::run::run_until(text, &name, &dir, &[], None, 1e9, Some(stop), &mut log).unwrap();
        gh::run::run_until(text, &name, &dir, &[], None, 1e9, None, &mut log).unwrap();
        let read = |n: &str| RunOutput::read(&dir.join(format!("{n}.h5"))).unwrap();
        let (a, b) = (read("whole"), read(&name));
        let mut same = true; let mut rows = 0;
        for s in ["constraints", "horizon"] { let (x, y) = (&a.series(s).unwrap().rows, &b.series(s).unwrap().rows); same &= x.len() == y.len() && x.iter().flatten().zip(y.iter().flatten()).all(|(u, v)| u.to_bits() == v.to_bits()); rows += x.len(); }
        println!("GH moving hole (v = 0.3), changing excision, stopped before step {stop} of 6: {rows} rows, identical bits: {same}");
        if stop == 1 { for r in &a.series("horizon").unwrap().rows { println!("   horizon {}", r.iter().map(|v| format!("{v:.5}")).collect::<Vec<_>>().join(" ")); } }
    }
    let _ = sgb::runfile::is_sgb("");
}
