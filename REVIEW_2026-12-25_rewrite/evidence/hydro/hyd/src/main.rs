mod bal;
mod boost;
mod geo;
mod late;
mod last;
mod star;
fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    match a[0].as_str() {
        "geo" => geo::run(&a[1], &a[2]),
        "bal" => bal::run(),
        "rest" => late::rest(&a[1..]),
        "binding" => late::binding(),
        "fuzz" => late::fuzz(),
        "sib" => late::sib(),
        "fuzz2" => last::fuzz2(),
        "drain" => last::drain(&a[1..]),
        "sib2" => last::sib2(),
        "perf" => last::perf(),
        "apr" => last::apr(),
        "floor" => last::floor(&a[1..]),
        "boost" => boost::run(),
        "drag" => boost::drag(),
        _ => panic!("unknown"),
    }
}
pub fn read(path: &str) -> Vec<f64> {
    std::fs::read(path).unwrap().chunks(8).map(|c| f64::from_le_bytes(c.try_into().unwrap())).collect()
}
pub fn write(path: &str, v: &[f64]) {
    std::fs::write(path, v.iter().flat_map(|x| x.to_le_bytes()).collect::<Vec<u8>>()).unwrap();
}
