//! The hash of the operations that lead to each result (areas/kernels/tape.h gives the same for a kernel's text).
use super::emit::Traced;
use super::real::Node;

fn mix(mut h: u64, w: [u64; 6]) -> u64 { for x in w { h ^= x; h = h.wrapping_mul(0xBF58476D1CE4E5B9); h ^= h >> 29; h = h.wrapping_mul(0x94D049BB133111EB); h ^= h >> 32; } h }
type Hash = [u64; 2];
fn set(op: u64, x: Hash, y: Hash) -> Hash {
    let w = [x[0], x[1], y[0], y[1], 0, 0];
    [mix(op.wrapping_mul(0x9E3779B97F4A7C15).wrapping_add(1), w), mix(op.wrapping_mul(0xD6E8FEB86659FD93).wrapping_add(2), w)]
}
/// The results' hashes on the path that the example's numbers (`load`, `arg`) take.
pub fn hashes(t: &Traced, load: impl Fn(u32, [i8; 3]) -> f64, arg: impl Fn(&str) -> f64) -> Vec<Hash> {
    let mut v: Vec<(Hash, f64)> = Vec::with_capacity(t.nodes.len());
    for n in &t.nodes {
        let g = |i: u32| v[i as usize];
        let two = |op: u64, a: u32, b: u32, x: f64, commutes: bool| { let (mut p, mut q) = (g(a).0, g(b).0); if commutes && q < p { std::mem::swap(&mut p, &mut q) } (set(op, p, q), x) };
        let one = |op: u64, a: u32, x: f64| (set(op, g(a).0, [0; 2]), x);
        let b = |x: bool| ([0; 2], x as u8 as f64);
        let r = match *n {
            Node::Const(c) => (set(0, [c, 0], [0; 2]), f64::from_bits(c)),
            Node::Arg(s) => (set(1, [s.bytes().fold(0xCBF29CE484222325u64, |h, c| (h ^ c as u64).wrapping_mul(0x100000001B3)), 0], [0; 2]), arg(s)),
            Node::Load(f, o) => (set(2, [f as u64, ((o[0] as i64 + 8) * 65536 + (o[1] as i64 + 8) * 256 + o[2] as i64 + 8) as u64], [0; 2]), load(f, o)),
            Node::Add(x, y) => two(3, x, y, g(x).1 + g(y).1, true),
            Node::Sub(x, y) => two(4, x, y, g(x).1 - g(y).1, false),
            Node::Mul(x, y) => two(5, x, y, g(x).1 * g(y).1, true),
            Node::Div(x, y) => two(6, x, y, g(x).1 / g(y).1, false),
            Node::Neg(x) => one(7, x, -g(x).1),
            Node::Sqrt(x) => one(8, x, g(x).1.sqrt()),
            Node::Abs(x) => one(9, x, g(x).1.abs()),
            Node::Max(x, y) => two(10, x, y, g(x).1.max(g(y).1), false),
            Node::Ln(x) => one(12, x, g(x).1.ln()),
            Node::Ge(x, y) => b(g(x).1 >= g(y).1),
            Node::Gt(x, y) => b(g(x).1 > g(y).1),
            Node::Ne(x, y) => b(g(x).1 != g(y).1),
            Node::Or(x, y) => b(g(x).1 != 0.0 || g(y).1 != 0.0),
            Node::Sel(m, x, y) => if g(m).1 != 0.0 { g(x) } else { g(y) },
        };
        v.push(r);
    }
    t.out.iter().map(|&o| v[o as usize].0).collect()
}
/// Build the C++ program `text` and give the hashes that it prints for the numbers in `input`.
pub fn of_kernel(exe: &str, input: &[f64]) -> Vec<Hash> {
    let file = format!("{exe}.in");
    std::fs::write(&file, input.iter().flat_map(|x| x.to_ne_bytes()).collect::<Vec<u8>>()).unwrap();
    let o = std::process::Command::new(exe).arg(&file).output().unwrap();
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    String::from_utf8(o.stdout).unwrap().lines().map(|l| { let mut w = l.split(' ').map(|x| u64::from_str_radix(x, 16).unwrap()); [w.next().unwrap(), w.next().unwrap()] }).collect()
}
pub fn build(text: &str, name: &str) -> String {
    let exe = format!("{}/{name}", std::env::var("TMPDIR").unwrap());
    std::fs::write(format!("{exe}.cpp"), text).unwrap();
    let o = std::process::Command::new("g++").args(["-O1", "-w", "-std=c++17", "-o", &exe, &format!("{exe}.cpp")]).output().unwrap();
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr).lines().take(12).collect::<Vec<_>>().join("\n"));
    exe
}
