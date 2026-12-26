// P6g: the guide's example GH run file through gh::run::run (keys changed on the command line: levels, points, boundary, t_end, spin, velocity, position, follow, from_horizon).
use numerical_relativity::{run::output::RunOutput, spacetime::gh};
use std::collections::HashMap;
fn main() {
    let o: HashMap<String, String> = std::env::args().skip(1).map(|a| { let (k, v) = a.split_once('=').unwrap(); (k.to_string(), v.to_string()) }).collect();
    let k = |n: &str, d: &str| o.get(n).cloned().unwrap_or(d.into());
    let name = k("name", "guide");
    let text = format!("format = 3\n[grid]\nspacing = 0.4\npoints = {}\nlevels = {}\nboundary = \"{}\"\nfollow = {}\n[initial_data]\nkind = \"kerr_schild\"\nmass = 1.0\nspin = {}\nposition = [{}, 0.0, 0.0]\nvelocity = [{}, 0.0, 0.0]\n[evolution]\nformulation = \"gh\"\nt_end = {}\ncourant = 0.25\ndissipation = 0.1\n[evolution.gh]\ngamma0 = 1.0\ngauge_source = \"initial\"\nshift_term = true\n[excision]\nradius = 1.5\nfrom_horizon = {}\nbuffer = 0.75\n[[observe]]\nkind = \"constraints\"\nevery = 5.0\n[[observe]]\nkind = \"horizon\"\nevery = 5.0\n",
        k("points", "41"), k("levels", "1"), k("boundary", "radiative"), k("follow", "true"), k("spin", "0.0"), k("position", "0.0"), k("velocity", "0.0"), k("t", "50.0"), k("from_horizon", "true"));
    let text = if k("from_horizon", "true") == "false" { text.replace("buffer = 0.75\n", "") } else { text };
    let text = text.replace("every = 5.0", &format!("every = {}", k("every", "5.0")));
    let dir = std::path::PathBuf::from("<SCRATCH>/areas/gh-sgb-cosmo/p6_parse/out_guide").join(&name);
    let _ = std::fs::remove_dir_all(&dir);
    let mut log = Vec::new();
    let e = gh::run::run(&text, &name, &dir, &[], None, 1e9, &mut |l| log.push(l.to_string()));
    println!("--- {o:?}: {:?}", e.as_ref().map_err(|e| e.to_string()));
    for l in log.iter().filter(|l| !l.starts_with("step")) { println!("    log: {l}"); }
    if let Ok(o) = RunOutput::read(&dir.join(format!("{name}.h5"))) {
        println!("    result = {:?}", o.attr("result"));
        println!("    constraints: t |C| H M;  horizon: t found area M_irr mean_radius x y z");
        for s in ["constraints", "horizon"] { if let Some(x) = o.series(s) { for r in &x.rows { println!("    {s}: {}", r.iter().map(|v| format!("{v:.4e}")).collect::<Vec<_>>().join(" ")); } } }
    }
}
