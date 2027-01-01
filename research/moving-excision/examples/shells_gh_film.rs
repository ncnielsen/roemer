//! Pictures for a film of the moving hole (docs/plan_shells_s3_motion.md, note 3): an illustration, not a judged run.
//!
//! cargo run --release -p moving-excision --example shells_gh_film -- <speed> <n_per_m> <t_end> <out_dir> [steps between frames, default 2n] [minutes between saved states, default 30]
//!
//! The run is F5's (Kerr-Schild, spin 0.7, shell and box, W2), from the same library. Writes <out_dir>/film_v<speed>_n<n>.f32: one line of JSON, then frames of equal
//! length in single precision, little-endian: t, the hole's centre, x of the box's first point; lapse and error at the box's points with z = 0 (x outermost; NaN
//! where the box is not evolved); lapse and error at the shell's points, interpolated to z = 0 (radius outermost, then the angle in the plane).
//! The error is the root of the summed squares of the ten g_ab against the exact solution. Beside it a .csv with the run's measures, and the saved state:
//! the same command goes on from there. tools/film_shells_s3_motion.py draws the film.

use moving_excision::exact::{Hole, Moving};
use moving_excision::gh_shell::{Cure, Params, Sim};
use numerical_relativity::spacetime::gh::equations::split;
use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI};
use std::io::{BufReader, BufWriter, Read, Write};
use std::time::{Duration, Instant};

/// Ghost layers of `gh_shell`.
const G: usize = 3;

/// Lapse and the ten errors of g_ab.
fn values(g: &[f64], e: &[f64; 10]) -> [f64; 11] {
    std::array::from_fn(|k| if k == 0 { split(&g[..10]).alpha } else { g[k - 1] - e[k - 1] })
}

fn norm(v: &[f64; 11]) -> f64 {
    v[1..].iter().map(|x| x * x).sum::<f64>().sqrt()
}

/// The shell's angles in the plane z = 0: angle, patch, position along the patch. Patches 0 and 1 are ±x, 2 and 3 are ±y.
fn plane(na: usize) -> Vec<(f64, usize, usize)> {
    let mut o = Vec::new();
    for p in 0..4 {
        for a in 0..na {
            let t = -FRAC_PI_4 + (a as f64 + 0.5) * FRAC_PI_2 / na as f64;
            // ±(1, tan t) on ±x, ±(tan t, 1) on ±y
            let f = if p < 2 { t } else { FRAC_PI_2 - t } + if p % 2 == 1 { PI } else { 0.0 };
            o.push((f.rem_euclid(2.0 * PI), p, a));
        }
    }
    o.sort_by(|a, b| a.0.total_cmp(&b.0));
    o
}

fn frame(s: &Sim, mv: &Moving, angles: &[(f64, usize, usize)]) -> Vec<f32> {
    let (h, c, half) = (s.h, s.p.v * s.t, s.p.half);
    let win = (c / h + 0.5).floor();
    let x0 = (win - G as f64) * h - half;
    let mut o = vec![s.t as f32, c as f32, x0 as f32];
    let (mut lapse, mut error) = (Vec::new(), Vec::new());
    for i in 0..s.nx {
        for j in 0..s.n {
            let (x, y) = (x0 + i as f64 * h - c, (j as f64 - G as f64) * h - half);
            let inside = (G..s.nx - G).contains(&i) && (G..s.n - G).contains(&j);
            let v = if inside && (mv.gamma * x).hypot(y) >= s.p.r_cut { values(&s.cu[(i * s.n + j) * s.nz + G], &mv.at([x, y, 0.0]).g) } else { [f64::NAN; 11] };
            lapse.push(v[0] as f32);
            error.push(norm(&v) as f32);
        }
    }
    o.append(&mut lapse);
    o.append(&mut error);
    let (m, layers) = (s.na + 2 * G, s.nr + 1 + 2 * G);
    for i in G..=G + s.nr {
        for &(_, p, a) in angles {
            // six points across the plane, which lies half-way between two of them
            let mut v = [0.0; 11];
            for (k, w) in [3.0, -25.0, 150.0, 150.0, -25.0, 3.0].into_iter().enumerate() {
                let z = G + s.na / 2 - 3 + k;
                let (a, b) = if p < 2 { (G + a, z) } else { (z, G + a) };
                let x = s.spos(p, i, a, b);
                let u = values(&s.su[((p * layers + i) * m + a) * m + b], &mv.at([x[0] / mv.gamma, x[1], x[2]]).g);
                (0..11).for_each(|f| v[f] += w / 256.0 * u[f]);
            }
            lapse.push(v[0] as f32);
            error.push(norm(&v) as f32);
        }
    }
    o.append(&mut lapse);
    o.append(&mut error);
    o
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    assert!((5..=7).contains(&a.len()), "usage: shells_gh_film <speed> <n_per_m> <t_end> <out_dir> [steps between frames] [minutes between saved states]");
    let (v, n, t_end): (f64, usize, f64) = (a[1].parse().unwrap(), a[2].parse().unwrap(), a[3].parse().unwrap());
    assert!(n % 4 == 0, "the shell's thickness needs a multiple of 4");
    let between: usize = a.get(5).map_or(2 * n, |x| x.parse().unwrap());
    let every = Duration::from_secs_f64(60.0 * a.get(6).map_or(30.0, |m| m.parse().unwrap()));
    let out = std::path::PathBuf::from(&a[4]);
    std::fs::create_dir_all(&out).unwrap();
    let name = |e: &str| out.join(format!("film_v{v}_n{n}.{e}"));
    let (film, csv, state) = (name("f32"), name("csv"), name("state"));
    if std::fs::read_to_string(&csv).is_ok_and(|t| t.lines().last().is_some_and(|l| l.starts_with("# completed") || l.starts_with("# stopped"))) {
        eprintln!("{}: is there already", film.display());
        return;
    }
    let p = Params::moving(Hole::KerrSchild(0.7), v, Cure::W2, n, true);
    let mut s = Sim::new(p);
    let mv = Moving::new(s.p.hole, v);
    let angles = plane(s.na);
    let list = angles.iter().map(|a| format!("{:.9}", a.0)).collect::<Vec<_>>().join(",");
    let [pole, side] = mv.horizon();
    let head = format!(
        "{{\"v\":{v},\"n\":{n},\"gamma\":{},\"h\":{},\"half\":{},\"nx\":{},\"ny\":{},\"y0\":{},\"nr\":{},\"r_in\":{},\"r_cut\":{},\"r_out\":{},\"horizon\":{side},\"horizon_pole\":{pole},\"angles\":[{list}]}}\n",
        mv.gamma, s.h, s.p.half, s.nx, s.n, -s.p.half - G as f64 * s.h, s.nr + 1, s.p.r_in, s.p.r_cut, s.p.r_out
    );
    let length = 4 * (3 + 2 * s.nx * s.n + 2 * (s.nr + 1) * angles.len());
    let mut text = String::from("t,metric,constraint,shell_max,box_max,edge,wall_s\n");
    let (mut count, mut before) = (0usize, 0.0);
    let resumed = state.exists();
    if resumed {
        let mut r = BufReader::with_capacity(1 << 20, std::fs::File::open(&state).unwrap());
        let mut b = [[0u8; 8]; 3];
        b.iter_mut().for_each(|b| r.read_exact(b).unwrap());
        count = u64::from_le_bytes(b[0]) as usize;
        before = f64::from_le_bytes(b[1]);
        let mut old = vec![0u8; u64::from_le_bytes(b[2]) as usize];
        r.read_exact(&mut old).unwrap();
        text = String::from_utf8(old).unwrap();
        s.load(&mut r).unwrap();
        // frames written after the saved state are written again
        let f = std::fs::OpenOptions::new().write(true).open(&film).unwrap();
        let want = (head.len() + count * length) as u64;
        assert!(f.metadata().unwrap().len() >= want, "the film is shorter than its saved state says");
        f.set_len(want).unwrap();
        eprintln!("goes on from t = {:.2}, frame {count}", s.t);
    } else {
        std::fs::write(&film, &head).unwrap();
    }
    let mut f = std::fs::OpenOptions::new().append(true).open(&film).unwrap();
    let start = Instant::now();
    let mut saved = Instant::now();
    let mut fresh = !resumed;
    let status = loop {
        if !fresh {
            (0..between).for_each(|_| s.step());
        }
        fresh = false;
        let b: Vec<u8> = frame(&s, &mv, &angles).iter().flat_map(|x| x.to_le_bytes()).collect();
        assert!(b.len() == length);
        f.write_all(&b).unwrap();
        count += 1;
        let d = s.diag();
        let wall = before + start.elapsed().as_secs_f64();
        text += &format!("{:.4},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{wall:.1}\n", d.t, d.metric, d.constraint, d.shell_max, d.box_max, d.edge);
        std::fs::write(&csv, &text).unwrap();
        // rule G2
        if !(d.metric.is_finite() && d.constraint.is_finite() && d.shell_max.max(d.box_max) <= 1.0) {
            break "stopped: an error above 1 or not finite";
        }
        if d.edge < 0.0 {
            break "stopped: signals enter at the inner edge";
        }
        if d.t >= t_end - 1e-9 {
            break "completed";
        }
        if saved.elapsed() >= every {
            f.sync_all().unwrap();
            let tmp = name("state.tmp");
            let mut w = BufWriter::with_capacity(1 << 20, std::fs::File::create(&tmp).unwrap());
            w.write_all(&(count as u64).to_le_bytes()).unwrap();
            w.write_all(&wall.to_le_bytes()).unwrap();
            w.write_all(&(text.len() as u64).to_le_bytes()).unwrap();
            w.write_all(text.as_bytes()).unwrap();
            s.save(&mut w).unwrap();
            w.into_inner().unwrap().sync_all().unwrap();
            std::fs::rename(&tmp, &state).unwrap();
            saved = Instant::now();
        }
    };
    text += &format!("# {status} at t = {:.2}, {count} frames, wall {:.1} s\n", s.t, before + start.elapsed().as_secs_f64());
    std::fs::write(&csv, &text).unwrap();
    let _ = std::fs::remove_file(&state);
    eprintln!("{}: {status} at t = {:.2}, {count} frames", film.display(), s.t);
}
