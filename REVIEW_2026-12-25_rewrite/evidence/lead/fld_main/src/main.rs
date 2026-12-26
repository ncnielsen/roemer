mod s;
fn main() {
    match std::env::args().nth(1).as_deref() { Some("s1") => s::boson_main(), Some("s2") => s::proca_main(), _ => panic!("s1 or s2") }
}
