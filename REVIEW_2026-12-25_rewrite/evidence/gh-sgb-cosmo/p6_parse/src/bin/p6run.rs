// P6b: what a run does with an excised sphere outside the horizon, and with the ring singularity on the grid.
use numerical_relativity::spacetime::gh;
use numerical_relativity::run::output::RunOutput;
fn main() {
    let dir = std::path::PathBuf::from("<SCRATCH>/areas/gh-sgb-cosmo/p6_parse/out");
    let _ = std::fs::remove_dir_all(&dir);
    for (name, spin, r, t) in [("inside", "0.0", "1.5", "2.0"), ("outside", "0.0", "3.0", "2.0"), ("ring", "0.9", "0.5", "1.0")] {
        let text = format!("format = 3\n[grid]\nspacing = 0.4\npoints = 29\nlevels = 1\n[initial_data]\nkind = \"kerr_schild\"\nmass = 1.0\nspin = {spin}\n[evolution]\nformulation = \"gh\"\nt_end = {t}\n[evolution.gh]\ngamma0 = 1.0\n[excision]\nradius = {r}\n[[observe]]\nkind = \"constraints\"\nevery = 1.0\n[[observe]]\nkind = \"horizon\"\nevery = 1.0\n");
        let mut log = Vec::new();
        let e = gh::run::run(&text, name, &dir, &[], None, 1e9, &mut |l| log.push(l.to_string()));
        println!("--- {name}: excision radius {r}, spin {spin}: {:?}", e.as_ref().map_err(|e| e.to_string()));
        for l in &log { println!("    log: {l}"); }
        if let Ok(o) = RunOutput::read(&dir.join(format!("{name}.h5"))) {
            println!("    result = {:?}", o.attr("result"));
            for s in ["constraints", "horizon"] { if let Some(x) = o.series(s) { for r in &x.rows { println!("    {s}: {}", r.iter().map(|v| format!("{v:.4e}")).collect::<Vec<_>>().join(" ")); } } }
        }
    }
}
