// Probes of the equations of state and the magnetised fluid (public copy of the core crate).
mod c2p;
mod cost;
mod count;
mod geo;
mod outer;
mod table;
mod tests;
mod thermo;
mod wave;
fn main() {
    let a: Vec<String> = std::env::args().collect();
    if let Ok(v) = std::env::var("MUT") { numerical_relativity::hydro::mhd::MUT.store(v.parse().unwrap(), std::sync::atomic::Ordering::Relaxed); }
    match a.get(1).map(|s| s.as_str()) {
        Some("geo") => geo::geo(&a[2], &a[3]),
        Some("rates") => geo::rates(&a[2], &a[3]),
        Some("c2p") => c2p::run(&a[2..]),
        Some("outer") => outer::run(),
        Some("tests") => tests::run(&a[2..]),
        Some("table") => table::run(&a[2]),
        Some("wave") => wave::run(),
        Some("thermo") => thermo::run(),
        Some("nan") => table::nan(),
        Some("cost") => cost::run(),
        Some("count") => count::run(),
        _ => eprintln!("geo in out | rates in out | c2p ..."),
    }
}
pub fn read(f: &str) -> Vec<f64> {
    std::fs::read(f).unwrap().chunks_exact(8).map(|b| f64::from_le_bytes(b.try_into().unwrap())).collect()
}
pub fn write(f: &str, v: &[f64]) {
    let mut o = Vec::with_capacity(v.len() * 8);
    for x in v {
        o.extend_from_slice(&x.to_le_bytes());
    }
    std::fs::write(f, o).unwrap();
}
/// xorshift64* in [0, 1)
pub struct Rng(pub u64);
impl Rng {
    pub fn f(&mut self) -> f64 {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        (self.0.wrapping_mul(0x2545F4914F6CDD1D) >> 11) as f64 / (1u64 << 53) as f64
    }
    pub fn r(&mut self, a: f64, b: f64) -> f64 {
        a + (b - a) * self.f()
    }
    /// log-uniform
    pub fn l(&mut self, a: f64, b: f64) -> f64 {
        (self.r(a.ln(), b.ln())).exp()
    }
}
