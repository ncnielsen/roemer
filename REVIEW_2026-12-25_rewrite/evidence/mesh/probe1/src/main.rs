//! Accuracy of the refinement interface, measured with the program's right-hand side (or its linear wave part).
mod bo;
mod wave;
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let res = || -> Vec<usize> { a[2].split(',').map(|v| v.parse().unwrap()).collect() };
    let num = |i: usize, d: f64| a.get(i).map_or(d, |v| v.parse().unwrap());
    match a[1].as_str() {
        "in" | "out" => wave::one_d(&a[1], &res(), num(3, 0.25), num(4, 0.1), a.get(5).map(|s| s.as_str())),
        "2d" => wave::two_d(&res(), num(3, 30.0), num(4, 0.1), a.get(5).map(|s| s.as_str()).filter(|s| !s.is_empty()), num(6, 0.0) as usize),
        "round" => wave::round(&res(), [num(3, 0.0), num(4, 0.0)], 0.1, a.get(5).map(|s| s.as_str()).filter(|s| !s.is_empty())),
        "gauge" => wave::gauge(&res(), num(3, 0.1)),
        "trap" => wave::trap(a[2].parse().unwrap(), &a[3]),
        _ => panic!("which test?"),
    }
}
