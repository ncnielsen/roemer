//! Print the series of a `roemer` HDF5 output as CSV: `cargo run --example h5dump -- FILE.h5 [SERIES]`
//! (SERIES as in the file: the observer's kind, or kind_i when a run file has several of one kind).
use numerical_relativity::run::output::RunOutput;

fn main() -> Result<(), String> {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let o = RunOutput::read(std::path::Path::new(a.first().ok_or("usage: h5dump FILE.h5 [SERIES]")?))?;
    // every observer's series: its kind, or kind_i when a run file has several of that kind
    let kinds = ["constraints", "adm", "horizon", "track", "psi4", "waves", "fluid", "magnetic"];
    let mut names: Vec<String> = kinds.iter().map(|k| k.to_string()).collect();
    for k in kinds {
        names.extend((1..=32).map(|i| format!("{k}_{i}")));
    }
    for name in &names {
        if a.get(1).is_some_and(|s| s != name) {
            continue;
        }
        if let Some(s) = o.series(name) {
            println!("# {name}: {}", s.columns.join(", "));
            for r in &s.rows {
                println!("{}", r.iter().map(|v| format!("{v:.6e}")).collect::<Vec<_>>().join(", "));
            }
        }
    }
    Ok(())
}
