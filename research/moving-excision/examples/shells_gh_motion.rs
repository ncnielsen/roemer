//! Stage S3 in motion (docs/plan_shells_s3_motion.md): one test, one speed, one grid.
//!
//! cargo run --release -p moving-excision --example shells_gh_motion -- <test> <w1|w2> <speed> <n_per_m> <t_end> <out_dir> [minutes between saved states, default 30]
//!
//! test: f2 shell alone; f3a the same with the advection 1 % too slow; f3b with the inner edge at 3.0M and a kicked twin; f3c shell and box, released points one
//! step late; f4 the harmonic hole, shell and box; f5 Kerr–Schild with spin 0.7, shell and box; f5k with a kicked twin; f6 in a long box at rest.
//! Writes <out_dir>/<test>_<variant>_v<speed>_n<n>.csv, one line every 2n + 1 steps (about 0.5M), and beside it <name>.state, from which the same command
//! goes on after an interruption. A finished run is left alone. The state is removed at the end.

use moving_excision::exact::Hole;
use moving_excision::gh_shell::{Cure, Params, Sim};
use std::io::{BufReader, BufWriter, Read, Write};
use std::time::{Duration, Instant};

fn main() {
    let a: Vec<String> = std::env::args().collect();
    assert!(a.len() == 7 || a.len() == 8, "usage: shells_gh_motion <f2|f3a|f3b|f3c|f4|f5|f5k|f6> <w1|w2> <speed> <n_per_m> <t_end> <out_dir> [minutes]");
    let test = a[1].as_str();
    let cure = match a[2].as_str() {
        "w1" => Cure::W1,
        "w2" => Cure::W2,
        v => panic!("unknown variant {v}"),
    };
    let (v, n, t_end): (f64, usize, f64) = (a[3].parse().unwrap(), a[4].parse().unwrap(), a[5].parse().unwrap());
    assert!(n % 4 == 0, "the shell's thickness needs a multiple of 4");
    let every = Duration::from_secs_f64(60.0 * a.get(7).map_or(30.0, |m| m.parse().unwrap()));
    let (cart, twin) = match test {
        "f2" | "f3a" => (false, false),
        "f3b" => (false, true),
        "f3c" | "f4" | "f5" | "f6" => (true, false),
        "f5k" => (true, true),
        t => panic!("unknown test {t}"),
    };
    let hole = if test == "f4" { Hole::Harmonic } else { Hole::KerrSchild(0.7) };
    let mut p = Params::moving(hole, v, cure, n, cart);
    match test {
        "f3a" => p.advect = 0.99,
        "f3b" => (p.r_in, p.r_cut, p.r_out) = (3.0, 3.7, 4.25),
        "f3c" => p.late_release = true,
        "f6" => p.ahead = (v * t_end).ceil() + 1.0,
        _ => {}
    }
    let out = std::path::PathBuf::from(&a[6]);
    std::fs::create_dir_all(&out).unwrap();
    let tag = format!("{test}_{}_v{v}_n{n}", a[2]);
    let (csv, state) = (out.join(format!("{tag}.csv")), out.join(format!("{tag}.state")));
    let old = std::fs::read_to_string(&csv).unwrap_or_default();
    if old.lines().last().is_some_and(|l| l.starts_with("# completed") || l.starts_with("# stopped")) {
        eprintln!("{tag}: is there already");
        return;
    }
    let mut s = Sim::new(p.clone());
    let mut k = twin.then(|| {
        let mut k = Sim::new(p);
        k.kick(1e-6);
        k
    });
    // the text written so far is part of the state: a line written after the last saved state is written again
    let mut text = String::new();
    let (mut reading, mut before) = (0usize, 0.0);
    let resumed = state.exists();
    if resumed {
        let mut r = BufReader::with_capacity(1 << 20, std::fs::File::open(&state).unwrap());
        let mut head = [[0u8; 8]; 3];
        for h in &mut head {
            r.read_exact(h).unwrap();
        }
        reading = u64::from_le_bytes(head[0]) as usize;
        before = f64::from_le_bytes(head[1]);
        let mut b = vec![0u8; u64::from_le_bytes(head[2]) as usize];
        r.read_exact(&mut b).unwrap();
        text = String::from_utf8(b).unwrap();
        s.load(&mut r).unwrap();
        if let Some(k) = &mut k {
            k.load(&mut r).unwrap();
        }
        eprintln!("{tag}: goes on from t = {:.2}", s.t);
    } else {
        text += &format!("# {tag}: shell 6 x {}^2 x {}, box {} x {} x {}, dt = {}\n", s.na, s.nr + 1, s.nx, s.n, s.nz, s.dt);
        text += "t,metric,constraint,shell_max,shell_max_r,box_max,edge,kick,ring_metric,ring_constraint,mass_ratio,place_x,place,released,wall_s\n";
    }
    let start = Instant::now();
    let wall = |before: f64| before + start.elapsed().as_secs_f64();
    let mut saved = Instant::now();
    let mut first = true;
    let status = loop {
        if !(first && resumed) {
            if !first {
                for _ in 0..2 * n + 1 {
                    s.step();
                    if let Some(k) = &mut k {
                        k.step();
                    }
                }
                reading += 1;
            }
            let d = s.diag();
            let kd = k.as_ref().map_or(0.0, |k| s.difference(k));
            let ring = if test == "f4" { s.ring(1.5, 2.4) } else { [f64::NAN; 2] };
            let finite = d.metric.is_finite() && d.constraint.is_finite();
            let look = finite && test != "f3b" && (test == "f4" || reading % 10 == 0);
            let hor = if look { s.horizon() } else { None };
            let (mass, px, pl) = hor.map_or((f64::NAN, f64::NAN, f64::NAN), |h| (h.ratio, h.place[0], h.place.iter().map(|x| x * x).sum::<f64>().sqrt()));
            text += &format!(
                "{:.4},{:.6e},{:.6e},{:.6e},{:.4},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.8},{:.3e},{:.3e},{},{:.1}\n",
                d.t, d.metric, d.constraint, d.shell_max, d.shell_max_r, d.box_max, d.edge, kd, ring[0], ring[1], mass, px, pl, s.released_total, wall(before)
            );
            std::fs::write(&csv, &text).unwrap();
            // rule G2; the control's edge lies where signals enter from the start
            if !finite || !(d.shell_max.max(d.box_max) <= 1.0) || !kd.is_finite() {
                break "stopped: an error above 1 or not finite";
            }
            if d.edge < 0.0 && test != "f3b" {
                break "stopped: signals enter at the inner edge";
            }
            if d.t >= t_end - 1e-9 {
                break "completed";
            }
        }
        first = false;
        if saved.elapsed() >= every {
            let tmp = state.with_extension("state.tmp");
            let mut w = BufWriter::with_capacity(1 << 20, std::fs::File::create(&tmp).unwrap());
            w.write_all(&(reading as u64).to_le_bytes()).unwrap();
            w.write_all(&wall(before).to_le_bytes()).unwrap();
            w.write_all(&(text.len() as u64).to_le_bytes()).unwrap();
            w.write_all(text.as_bytes()).unwrap();
            s.save(&mut w).unwrap();
            if let Some(k) = &k {
                k.save(&mut w).unwrap();
            }
            w.into_inner().unwrap().sync_all().unwrap();
            std::fs::rename(&tmp, &state).unwrap();
            saved = Instant::now();
        }
    };
    text += &format!("# {status} at t = {:.2}, wall {:.1} s\n", s.t, wall(before));
    std::fs::write(&csv, &text).unwrap();
    let _ = std::fs::remove_file(&state);
    eprintln!("{tag}: {status} at t = {:.2}, wall {:.1} s", s.t, wall(before));
}
