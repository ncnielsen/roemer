//! A Proca test field round a Kerr hole (release 0.12, in development): energy and angular momentum outside the horizon against time.
//!
//!     superradiance OUT.csv SPIN MU H_FINEST POINTS LEVELS T_END EXCISION_RADIUS DISSIPATION EVERY
//!
//! SR_FILTER=OMEGA,T0,T1: cleaner start data. The run goes to T1 first, and U = ∫ w(t) e^{iΩt} u(t) dt over T0 to T1 (w: Hann's window) becomes the start
//! data of the run proper, at t = 0. On the fixed background the equations are linear with coefficients that do not depend on time, so U solves them too, and
//! a mode e^{−iωt} is weighted with the window's transform at ω − Ω.
//!
//! Checkpoints: OUT.csv.ckpt every SR_CKPT_MIN minutes (15), and the same command continues from it; the file is removed at the end. A checkpoint of
//! another command is refused.
//!
//! SR_BLOB set: a Gaussian with every m instead of East's data; SR_KAPPA: the damping of the Gauss constraint (1). EXCISION_RADIUS is Kerr's radial coordinate on the excised spheroid; EVERY: measure each so many M.
use numerical_relativity::fields::proca::{ProcaField, P_A, P_B, P_E, P_FIELDS, P_PHI, P_Z};
use numerical_relativity::fields::superradiance::{amplitude_tree, azimuthal, blob, energy_and_spin_tree, flat, initial_data, shells, ProcaKernel, NF};
use numerical_relativity::spacetime::gh::data::KerrSchild;
use numerical_relativity::spacetime::gh::excision::Excision;
use numerical_relativity::spacetime::gh::grid::GhBoundary;
use numerical_relativity::spacetime::gh::tree::GhTree;
use rayon::prelude::*;
use std::io::{Read, Seek, Write};

/// The indices of the real and the imaginary part of each of the Proca field's 11 complex components.
fn pairs() -> impl Iterator<Item = (usize, usize)> {
    [(P_PHI, P_PHI + 1), (P_Z, P_Z + 1)].into_iter().chain([P_A, P_E, P_B].into_iter().flat_map(|b| (0..3).map(move |i| (b + i, b + 3 + i))))
}

type Boxes = Vec<Vec<Vec<f64>>>;

/// Where a run stands: `phase` 0 (the filter's run) or 1 (the run proper), the step the state belongs to, the energy at t = 0, the outputs' lengths.
struct Mark {
    phase: u64,
    step: u64,
    e0: f64,
    out: u64,
    shells: u64,
}

fn write_boxes<'a>(w: &mut impl Write, boxes: impl Iterator<Item = &'a [f64]>) -> std::io::Result<()> {
    let mut buf = Vec::new();
    for b in boxes {
        for c in b.chunks(1 << 20) {
            buf.clear();
            c.iter().for_each(|v| buf.extend_from_slice(&v.to_le_bytes()));
            w.write_all(&buf)?;
        }
    }
    Ok(())
}

fn read_box(r: &mut impl Read, b: &mut [f64]) -> std::io::Result<()> {
    let mut buf = Vec::new();
    for c in b.chunks_mut(1 << 20) {
        buf.resize(8 * c.len(), 0);
        r.read_exact(&mut buf)?;
        c.iter_mut().zip(buf.chunks_exact(8)).for_each(|(v, q)| *v = f64::from_le_bytes(q.try_into().unwrap()));
    }
    Ok(())
}

/// Written beside the old one and renamed, so that a stop while writing leaves the old one whole.
fn save(path: &str, what: &str, m: &Mark, tree: &GhTree, sum: Option<&Boxes>) -> std::io::Result<()> {
    let tmp = format!("{path}.tmp");
    let mut w = std::io::BufWriter::new(std::fs::File::create(&tmp)?);
    w.write_all(&(what.len() as u64).to_le_bytes())?;
    w.write_all(what.as_bytes())?;
    for v in [m.phase, m.step, m.e0.to_bits(), m.out, m.shells] {
        w.write_all(&v.to_le_bytes())?;
    }
    write_boxes(&mut w, tree.levels.iter().flatten().map(|b| b.grid.raw()))?;
    // the parents' states before the last step, which the next step's interpolation in time reads
    for b in tree.levels.iter().flatten() {
        let o = b.older().unwrap_or(&[]);
        w.write_all(&(o.len() as u64).to_le_bytes())?;
        write_boxes(&mut w, std::iter::once(o))?;
    }
    if let Some(sum) = sum {
        write_boxes(&mut w, sum.iter().flatten().map(|b| &b[..]))?;
    }
    w.into_inner().map_err(|e| e.into_error())?.sync_all()?;
    std::fs::rename(tmp, path)
}

fn load(path: &str, what: &str, tree: &mut GhTree, sum: &mut Boxes) -> std::io::Result<Mark> {
    let mut f = std::io::BufReader::new(std::fs::File::open(path)?);
    let mut q = [0u8; 8];
    let mut word = |f: &mut std::io::BufReader<std::fs::File>| f.read_exact(&mut q).map(|_| u64::from_le_bytes(q));
    let mut text = vec![0u8; word(&mut f)? as usize];
    f.read_exact(&mut text)?;
    assert!(text == what.as_bytes(), "{path} belongs to another run ({}); remove it to start again", String::from_utf8_lossy(&text));
    let m = Mark { phase: word(&mut f)?, step: word(&mut f)?, e0: f64::from_bits(word(&mut f)?), out: word(&mut f)?, shells: word(&mut f)? };
    tree.levels.iter_mut().flatten().try_for_each(|b| read_box(&mut f, b.grid.raw_mut()))?;
    for b in tree.levels.iter_mut().flatten() {
        let mut o = vec![0.0; word(&mut f)? as usize];
        read_box(&mut f, &mut o)?;
        b.set_older((!o.is_empty()).then_some(o));
    }
    if m.phase == 0 {
        sum.iter_mut().flatten().try_for_each(|b| read_box(&mut f, b))?;
    }
    Ok(m)
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    assert!(a.len() == 11, "usage: superradiance OUT.csv SPIN MU H_FINEST POINTS LEVELS T_END EXCISION_RADIUS DISSIPATION EVERY");
    let f = |i: usize| a[i].parse::<f64>().unwrap();
    let (spin, mu, hf, n, levels, t_end, rex, ko) = (f(2), f(3), f(4), f(5) as usize, f(6) as usize, f(7), f(8), f(9));
    let ks = KerrSchild { mass: 1.0, spin, position: [0.0; 3], velocity: [0.0; 3] };
    let h0 = hf * (1u64 << (levels - 1)) as f64;
    let mut tree = GhTree::nested_with(n, h0, levels, [0.0; 3], GhBoundary::Fixed, &flat()).unwrap();
    if std::env::var("SR_BLOB").is_ok() {
        tree.fill_with(|x, u| blob(&ks, [2.0, 1.0, 0.7], 0.7, [x[0], x[1], x[2]], u));
    } else {
        tree.fill_with(|x, u| initial_data(&ks, 1.0, 1.0 / (mu * mu), [x[0], x[1], x[2]], u));
    }
    // the finest box must hold the ergoregion (0.13); SR_ANY_LAYOUT=1 for the diagnostics of a layout that breaks the rule
    if std::env::var("SR_ANY_LAYOUT").map_or(true, |v| v != "1") {
        if let Err(e) = numerical_relativity::fields::superradiance_layout::check(&tree, &ks) {
            eprintln!("{e} (SR_ANY_LAYOUT=1 runs it anyway)");
            std::process::exit(1);
        }
    }
    tree.set_copy_reach(3).unwrap();
    tree.set_excision(Some(Excision::spheroid([0.0; 3], rex, spin))).unwrap();
    let field = ProcaField::new(mu, std::env::var("SR_KAPPA").map_or(1.0, |v| v.parse().unwrap()));
    let kernel = ProcaKernel(field.clone());
    let ckpt = format!("{}.ckpt", a[1]);
    let what = format!("{:?} {:?}", &a[2..], ["SR_BLOB", "SR_KAPPA", "SR_FILTER"].map(|k| std::env::var(k).ok()));
    let minutes = std::env::var("SR_CKPT_MIN").map_or(15.0, |v| v.parse::<f64>().unwrap());
    let mut sum: Boxes = if std::env::var("SR_FILTER").is_ok() { tree.levels.iter().map(|l| l.iter().map(|b| vec![0.0; b.grid.raw().len()]).collect()).collect() } else { Vec::new() };
    let mark = std::path::Path::new(&ckpt).exists().then(|| load(&ckpt, &what, &mut tree, &mut sum).unwrap());
    // the outputs: new, or cut back to where the checkpoint was written
    let open = |path: &str, keep: Option<u64>| {
        let mut f = std::fs::OpenOptions::new().create(true).write(true).truncate(keep.is_none()).open(path).unwrap();
        if let Some(n) = keep {
            f.set_len(n).unwrap();
            f.seek(std::io::SeekFrom::End(0)).unwrap();
        }
        f
    };
    let mut out = open(&a[1], mark.as_ref().map(|m| m.out));
    if let Some(m) = &mark {
        println!("continuing from {ckpt}: {} at step {}", if m.phase == 0 { "the filter's run" } else { "the run" }, m.step);
    } else {
        writeln!(out, "t,energy,angular_momentum,seconds,amplitude_re,amplitude_im").unwrap();
    }
    // OUT.csv.shells: per measurement and shell of Kerr radius energy, angular momentum and the rms of Z, then |Phi_m|, m = -4..4, on three circles
    let mut sh = open(&format!("{}.shells", a[1]), mark.as_ref().map(|m| m.shells));
    let edges = [1.0 + (1.0 - spin * spin).sqrt(), 1.5, 2.0, 3.0, 5.0, 10.0, 20.0, 1e9];
    let (dt, t0) = (0.25 * h0, std::time::Instant::now());
    let mut gpu = numerical_relativity_gpu::superradiance::tree(&tree, &kernel, ko).unwrap();
    let mut saved = std::time::Instant::now();
    let filter = std::env::var("SR_FILTER").ok().filter(|_| mark.as_ref().is_none_or(|m| m.phase == 0));
    if let Some(v) = filter {
        let v: Vec<f64> = v.split(',').map(|x| x.parse().unwrap()).collect();
        let (omega, w0, w1) = (v[0], v[1], v[2]);
        let stride = ((1.6 / dt).round() as usize).max(1);
        for s in mark.as_ref().map_or(0, |m| m.step as usize) + 1..=(w1 / dt).round() as usize {
            gpu.step(dt).unwrap();
            let t = s as f64 * dt;
            if s % stride != 0 || t <= w0 || t >= w1 {
                continue;
            }
            gpu.download(&mut tree).unwrap();
            let w = (std::f64::consts::PI * (t - w0) / (w1 - w0)).sin().powi(2) * 2.0 * stride as f64 * dt / (w1 - w0);
            let (c, n) = (w * (omega * t).cos(), w * (omega * t).sin());
            for (l, sl) in tree.levels.iter().zip(&mut sum) {
                for (b, sb) in l.iter().zip(sl) {
                    sb.par_chunks_mut(NF).zip(b.grid.raw().par_chunks(NF)).for_each(|(o, u)| {
                        for (re, im) in pairs() {
                            o[re] += c * u[re] - n * u[im];
                            o[im] += n * u[re] + c * u[im];
                        }
                    });
                }
            }
            if saved.elapsed().as_secs_f64() >= 60.0 * minutes {
                let m = Mark { phase: 0, step: s as u64, e0: 0.0, out: out.metadata().unwrap().len(), shells: sh.metadata().unwrap().len() };
                save(&ckpt, &what, &m, &tree, Some(&sum)).unwrap();
                saved = std::time::Instant::now();
            }
        }
        for (l, sl) in tree.levels.iter_mut().zip(&sum) {
            for (b, sb) in l.iter_mut().zip(sl) {
                b.grid.raw_mut().par_chunks_mut(NF).zip(sb.par_chunks(NF)).for_each(|(u, o)| u[..P_FIELDS].copy_from_slice(&o[..P_FIELDS]));
                b.set_older(None); // the state before the last step is the filter run's, not the new data's
            }
        }
        // the filter's boxes leave the card first: both sets together need twice the memory (121 points: 2 × 19 GB)
        drop(gpu);
        gpu = numerical_relativity_gpu::superradiance::tree(&tree, &kernel, ko).unwrap();
        println!("start data filtered at {omega} over {w0} to {w1}, {:.0} s", t0.elapsed().as_secs_f64());
    }
    let every = ((f(10) / dt).round() as usize).max(1);
    let (first, mut e0) = mark.as_ref().filter(|m| m.phase == 1).map_or((0, 0.0), |m| (m.step as usize, m.e0));
    for s in first..=(t_end / dt).round() as usize {
        if s % every != 0 {
            gpu.step(dt).unwrap();
            continue;
        }
        gpu.download(&mut tree).unwrap();
        if s > first && saved.elapsed().as_secs_f64() >= 60.0 * minutes {
            let m = Mark { phase: 1, step: s as u64, e0, out: out.metadata().unwrap().len(), shells: sh.metadata().unwrap().len() };
            save(&ckpt, &what, &m, &tree, None).unwrap();
            saved = std::time::Instant::now();
        }
        let [e, j] = energy_and_spin_tree(&tree, &field, &ks);
        let c = amplitude_tree(&tree, 1.0 / (mu * mu), 3.0);
        if s == 0 {
            e0 = e;
        }
        write!(sh, "t {:.1}", s as f64 * dt).unwrap();
        for q in shells(&tree, &field, &ks, &edges) {
            write!(sh, " | {:.3e} {:.3e} {:.1e}", q[0] / e0, q[1] / e0, q[2] / e0.sqrt()).unwrap();
        }
        for (rho, z) in [(1.8, 0.15), (3.0, 0.5), (6.0, 0.5)] {
            write!(sh, " | m").unwrap();
            azimuthal(&tree, rho, z).iter().for_each(|v| write!(sh, " {:.1e}", v / e0.sqrt()).unwrap());
        }
        writeln!(sh).unwrap();
        writeln!(out, "{:.6},{:.10e},{:.10e},{:.1},{:.12e},{:.12e}", s as f64 * dt, e / e0, j / e0, t0.elapsed().as_secs_f64(), c[0], c[1]).unwrap();
        if !e.is_finite() || e > 1e3 * e0 {
            println!("stopped at t = {}: energy {e}", s as f64 * dt);
            return;
        }
        gpu.step(dt).unwrap();
    }
    let _ = std::fs::remove_file(&ckpt);
}
