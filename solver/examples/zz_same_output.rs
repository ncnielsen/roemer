use numerical_relativity::run::output::RunOutput;
fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let r = |p: &str| RunOutput::read(std::path::Path::new(p)).unwrap();
    let (x, y) = (r(&a[0]), r(&a[1]));
    let (mut n, mut bad) = (0, vec![]);
    for (name, s) in x.all_series() {
        match y.series(name) {
            None => bad.push(format!("{name} missing")),
            Some(t) => {
                if s.columns != t.columns || s.rows.len() != t.rows.len() { bad.push(format!("{name}: shape")); continue; }
                for (u, v) in s.rows.iter().flatten().zip(t.rows.iter().flatten()) { n += 1; if u.to_bits() != v.to_bits() { bad.push(format!("{name}: {u} {v}")); break; } }
            }
        }
    }
    for (name, _) in y.all_series() { if x.series(name).is_none() { bad.push(format!("{name} new")); } }
    println!("{n} values, result {:?}; {}", y.attr("result"), if bad.is_empty() { "SAME".to_string() } else { bad.join(", ") });
}
