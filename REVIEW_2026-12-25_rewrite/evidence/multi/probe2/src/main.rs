//! Probe B: the link between two computers over 127.0.0.1. Only the crates' own interface (feature `internals`).
//!   second ADDRESS:PORT FROM [again]     as `roemer assist` does it
//!   first ADDRESS:PORT STEPS MOVES       a tree of three levels on one card here and those of the second; compared with the processor
//!   run ADDRESS:PORT OUT FILE            a run file on both (`run_with`)
use numerical_relativity::mesh::refinement_tree::{FollowTarget, RefinedTree};
use numerical_relativity::run::cards::Cards;
use numerical_relativity::run::runner::RefinedStepper;
use numerical_relativity::spacetime::z4c::*;
use numerical_relativity::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
use numerical_relativity_gpu::multi::pair::Assistant;
use numerical_relativity_gpu::multi::{BlockedTree, Options, Patience};
use numerical_relativity_gpu::Gpu;
use std::net::TcpStream;
use std::time::Instant;

fn second(a: &[String]) {
    let mut at = a[0].clone();
    let again = a.get(2).is_some();
    loop {
        let here = Assistant::listen(&at, &a[1]).unwrap();
        at = here.address().unwrap().to_string();
        println!("listening on {at}");
        let t = Instant::now();
        let done = here.one_run(&Cards::default(), Patience::default(), &mut |l| println!("  {:.2} s: {l}", t.elapsed().as_secs_f64()));
        println!("ended after {:.1} s: {done:?}", t.elapsed().as_secs_f64());
        if !again {
            return;
        }
        std::thread::sleep(std::time::Duration::from_millis(200));
    }
}

fn tree() -> RefinedTree {
    let g = |n, h| Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
    let mut t = RefinedTree::new(vec![vec![(g(25, 0.8), [0.0; 3])], vec![(g(17, 0.4), [-2.4, 0.0, 0.0]), (g(13, 0.4), [4.0, 0.8, 0.0])], vec![(g(9, 0.2), [-2.4, 0.0, 0.0])]]).unwrap();
    t.levels[0][0].grid.set_radpower(Some(1.0));
    t.fill_from_adm(|x| {
        let a = (-((x[0] - 1.0).powi(2) + x[1] * x[1] + 0.5 * x[2] * x[2]) / 9.0).exp();
        ([1.0 + 0.02 * a, 0.0, 0.0, 1.0, -0.003 * a, 1.0], [0.0, 0.0, 0.002 * a, 0.0, 0.0, -0.01 * a], 1.0 - 0.05 * a, [0.03 + 0.02 * a, -0.02, 0.015])
    });
    let mut z = 7u64;
    for v in t.levels.iter_mut().flatten().flat_map(|b| b.grid.raw_mut().iter_mut()) {
        z = z.wrapping_mul(0x5851_f42d_4c95_7f2d).wrapping_add(0x1405_7b7e_f767_814f);
        *v += 1e-5 * ((z >> 33) as f64 / (1u64 << 31) as f64 - 0.5);
    }
    t
}

fn differ(a: &RefinedTree, b: &RefinedTree) -> usize {
    let mut d = 0;
    for l in 0..a.levels.len() {
        for i in 0..a.levels[l].len() {
            let (x, y) = (&a.levels[l][i], &b.levels[l][i]);
            d += (x.origin != y.origin) as usize;
            d += x.grid.raw().iter().zip(y.grid.raw()).filter(|(p, q)| p.to_bits() != q.to_bits()).count();
            d += match (a.older(l, i), b.older(l, i)) {
                (Some(x), Some(y)) => x.iter().zip(y).filter(|(p, q)| p.to_bits() != q.to_bits()).count(),
                (None, None) => 0,
                _ => 1,
            };
        }
    }
    d
}

fn first(a: &[String]) {
    let (steps, moves): (usize, bool) = (a[1].parse().unwrap(), a[2] != "0");
    let (mut cpu, mut mirror) = (tree(), tree());
    let p = Z4cParams::default();
    let start = Instant::now();
    let go = || -> Result<usize, String> {
        let socket = TcpStream::connect(&a[0]).map_err(|e| e.to_string())?;
        let options = Options { block_points: Some(9), assign: |b, s| (0..b.len()).map(|i| i % s.len()).collect(), pieces: Some(true) };
        let mut b = BlockedTree::on_two_computers(&mirror, vec![Gpu::open(0)?], options, socket, Patience::default())?;
        println!("built after {:.1} s: {}", start.elapsed().as_secs_f64(), b.describe());
        let mut d = 0;
        for s in 0..steps {
            cpu.step(0.1, &p, 0.1);
            b.step(0.1, &p, 0.1)?;
            if moves {
                let q = [[-2.4 - 0.5 * ((s + 1) % 2) as f64, 0.45 * ((s / 2) % 2) as f64, 0.0], [4.0, 0.8, 0.0]];
                let c = cpu.follow_to(1, FollowTarget::Punctures(&q)).map_err(|e| e.to_string())?;
                let g = b.follow(&mut mirror, 1, FollowTarget::Punctures(&q)).map_err(|e| e.to_string())?;
                assert_eq!(c, g);
            }
            b.download_into(&mut mirror)?;
            d += differ(&cpu, &mirror);
        }
        Ok(d)
    };
    let mut go = go;
    let r = go();
    println!("the first ended after {:.1} s: {}", start.elapsed().as_secs_f64(), match r { Ok(d) => format!("{d} values differ"), Err(e) => format!("error: {e}") });
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    match a[0].as_str() {
        "second" => second(&a[1..]),
        "first" => first(&a[1..]),
        "run" => {
            let text = std::fs::read_to_string(&a[3]).unwrap();
            let rf = numerical_relativity::run::runfile::parse(&format!("{text}\n[device]\nkind = \"gpu\"\ngpus = 1\nblock_points = 8\ncomputers = [\"{}\"]\n", a[1])).unwrap();
            let t = Instant::now();
            let opts = numerical_relativity_gpu::gpu_options().checkpoint_minutes(0.0);
            let r = numerical_relativity::run::runner::run_with(&rf, "x", std::path::Path::new(&a[2]), &[], &opts, |l| println!("  {:.1} s: {l}", t.elapsed().as_secs_f64()));
            println!("the first ended after {:.1} s: {r:?}", t.elapsed().as_secs_f64());
        }
        w => panic!("{w}?"),
    }
}
