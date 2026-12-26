// Probe of the review area gpu-host: per-step observers on star runs, bytes on the card, work per coarse step, a full card at a regrid.
use numerical_relativity::mesh::refinement_tree::FollowTarget;
use numerical_relativity::run::registry::{BuiltObserver, KeySpec, KeyType, ObserverArgs, ObserverEntry, Registry};
use numerical_relativity::run::runfile::{parse, parse_with};
use numerical_relativity::run::runner::{self, RefinedFluidStepper, RunOptions};
use numerical_relativity::run::{Need, ObserveCx, Observer, SystemKind, SystemView};
use numerical_relativity_gpu::device::tally;
use std::path::{Path, PathBuf};
use std::sync::atomic::Ordering::Relaxed;
use std::sync::{Arc, Mutex};

const AREA: &str = "<SCRATCH>/areas/gpu-host/out";
static SEEN: Mutex<Vec<(usize, f64, f64, f64)>> = Mutex::new(Vec::new());

fn dir(tag: &str) -> PathBuf {
    let d = Path::new(AREA).join(tag);
    let _ = std::fs::remove_dir_all(&d);
    d
}

/// Sums of D, of |S_x| and of all spacetime values that the observer is shown.
fn shown(view: &SystemView) -> (f64, f64, f64) {
    match view {
        SystemView::FluidTree(s) => {
            let (mut d, mut m, mut z) = (0.0, 0.0, 0.0);
            for f in s.ft.fluids.iter().flatten() {
                for c in f.u.iter() {
                    d += c[0];
                    m += c[1].abs();
                }
            }
            for n in s.ft.tree.levels.iter().flatten() {
                z += n.grid.raw().iter().sum::<f64>();
            }
            (d, m, z)
        }
        SystemView::Star(s) => {
            let (mut d, mut m) = (0.0, 0.0);
            for c in s.fz.fluid.u.iter() {
                d += c[0];
                m += c[1].abs();
            }
            (d, m, s.fz.grid.raw().iter().sum::<f64>())
        }
        _ => panic!("another system"),
    }
}

struct Watch(Need);
impl Observer for Watch {
    fn needs(&self) -> Need {
        self.0
    }
    fn has_every_step(&self) -> bool {
        true
    }
    fn every_step(&mut self, cx: &mut ObserveCx) -> numerical_relativity::Result<()> {
        let (d, m, z) = shown(&cx.view);
        SEEN.lock().unwrap().push((cx.s, d, m, z));
        Ok(())
    }
    fn observe(&mut self, cx: &mut ObserveCx) -> numerical_relativity::Result<Option<Vec<f64>>> {
        let (d, m, z) = shown(&cx.view);
        Ok(Some(vec![cx.t, d, m, z]))
    }
}
const KEYS: &[KeySpec] = &[KeySpec::new("need", KeyType::Text)];
fn watch(a: &ObserverArgs) -> numerical_relativity::Result<BuiltObserver> {
    let need = match a.spec.keys["need"].as_str().unwrap() {
        "all" => Need::All,
        "level" => Need::Level(1),
        "density" => Need::Density,
        _ => Need::Nothing,
    };
    Ok(BuiltObserver::new(["t", "D", "S", "Z"], Watch(need)))
}

fn need(kind: &str) {
    let mut r = Registry::builtin().clone();
    r.as_owner("ext", |r| r.observer(ObserverEntry::new("watch", watch).keys(KEYS).systems(&[SystemKind::FluidTree, SystemKind::PointStar]))).unwrap();
    let reg = Arc::new(r);
    let tree = "[grid]\nspacing = 1.5\npoints = 17\nlevels = 2\n[initial_data]\nkind = \"stars\"\n[[initial_data.star]]\nrho_c = 1.28e-3\nposition = [-1.0, 0.0, 0.0]\nvelocity = [0.4, 0.0, 0.0]\n";
    let point = "[grid]\nspacing = 1.0\npoints = 21\n[initial_data]\nkind = \"tov\"\nk = 100.0\ngamma = 2.0\nrho_c = 1.28e-3\n";
    for (name, grid, step) in [("tree", tree, 0.375), ("one level", point, 0.25)] {
        let mut all = Vec::new();
        for device in ["cpu", "gpu"] {
            let text = format!("format = 3\n{grid}[evolution]\nt_end = {}\n[checkpoint]\nkeep_last = true\n[device]\nkind = \"{device}\"\n[[observe]]\nkind = \"watch\"\nevery = {}\nneed = \"{kind}\"\n", 6.0 * step, 3.0 * step);
            let rf = parse_with(&text, &reg).unwrap();
            let d = dir(&format!("need_{kind}_{device}"));
            let opts: RunOptions = numerical_relativity_gpu::gpu_options().registry(reg.clone()).checkpoint_minutes(1e9);
            SEEN.lock().unwrap().clear();
            if kind == "density" {
                // stopped after 4 steps (a checkpoint there), then resumed to the end
                runner::run_with(&rf, "x", &d, &[], &opts.clone().stop_after_steps(Some(4)), |_| {}).unwrap();
                let e = runner::run_with(&rf, "x", &d, &[], &opts, |_| {});
                println!("{name}, {device}: stopped before step 5 and resumed: {}", match e { Ok(()) => "ended".into(), Err(e) => format!("ERROR {e}") });
                let _ = std::fs::remove_dir_all(&d);
                SEEN.lock().unwrap().clear();
            }
            runner::run_with(&rf, "x", &d, &[], &opts, |_| {}).unwrap();
            let rows = numerical_relativity::run::output::RunOutput::read(&d.join("x.h5")).unwrap().series("watch").unwrap().rows.clone();
            all.push((std::mem::take(&mut *SEEN.lock().unwrap()), rows));
        }
        println!("== {name}, needs() = {kind}: per step: s, D, |S_x|, spacetime (processor | card)");
        let same = |a: f64, b: f64| if a.to_bits() == b.to_bits() { "same".to_string() } else { format!("{:+.1e}", b - a) };
        for (a, b) in all[0].0.iter().zip(&all[1].0) {
            println!("  every_step s = {} | {}: D {:.12e} {}, S {:.6e} {}, Z {:.12e} {}", a.0, b.0, a.1, same(a.1, b.1), a.2, same(a.2, b.2), a.3, same(a.3, b.3));
        }
        for (a, b) in all[0].1.iter().zip(&all[1].1) {
            println!("  observed t = {} | {}: D {}, S {}, Z {}", a[0], b[0], same(a[1], b[1]), same(a[2], b[2]), same(a[3], b[3]));
        }
    }
}

fn mb(b: u64) -> f64 {
    b as f64 / 1e6
}

fn vacuum_text(n: usize, common: usize, chain: usize, x: f64) -> String {
    format!("format = 3\n[grid]\nspacing = 0.8\npoints = {n}\nlevels = 3\n[grid.chains]\nfrom = 2\npoints = {chain}\ncommon_points = {common}\n[initial_data]\nkind = \"punctures\"\n[[initial_data.puncture]]\nmass = 0.5\nposition = [{x}, 0.0125, 0.0125]\n[[initial_data.puncture]]\nmass = 0.5\nposition = [-{x}, 0.0125, 0.0125]\n[gauge]\ninitial = \"pre-collapsed\"\n[evolution]\nt_end = 0.4\n[device]\nkind = \"gpu\"\n")
}

fn merge_vacuum() {
    for free_first in [false, true] {
        tally::FREE_FIRST.store(free_first, Relaxed);
        let rf = parse(&vacuum_text(41, 41, 21, 2.4)).unwrap();
        let told = numerical_relativity_gpu::multi::room::on_one_card(&rf, Registry::builtin()).unwrap();
        let mut r = runner::build(&rf).unwrap();
        let base = tally::NOW.load(Relaxed);
        let mut g = numerical_relativity_gpu::refine_tree::GpuRefinedTree::new(&r).unwrap();
        g.step(0.2, &Default::default(), 0.1).unwrap();
        let start = tally::NOW.load(Relaxed) - base;
        let mut x = 2.4;
        let (mut peak, mut sizes) = (0, String::new());
        while r.levels[2].len() > 1 && x > 0.0 {
            x -= 0.2;
            sizes = format!("{:?}", r.levels[2].iter().map(|b| b.grid.n()).collect::<Vec<_>>());
            tally::PEAK.store(tally::NOW.load(Relaxed), Relaxed);
            g.follow(&mut r, 2, FollowTarget::Punctures(&[[x, 0.0, 0.0], [-x, 0.0, 0.0]])).unwrap();
            peak = tally::PEAK.load(Relaxed) - base;
        }
        g.step(0.2, &Default::default(), 0.1).unwrap();
        let after = tally::NOW.load(Relaxed) - base;
        println!("vacuum tree, old boxes freed first: {free_first}; foretold {:?}", told.iter().map(|(w, b)| format!("{w}: {:.1} MB", mb(*b))).collect::<Vec<_>>());
        println!("  held at the start {:.1} MB; at the merge at x = {x:.1} (level 3: {sizes} into {:?}) up to {:.1} MB; after it {:.1} MB", mb(start), r.levels[2].iter().map(|b| b.grid.n()).collect::<Vec<_>>(), mb(peak), mb(after));
    }
}

fn merge_star() {
    for free_first in [false, true] {
        tally::FREE_FIRST.store(free_first, Relaxed);
        let text = "format = 3\n[grid]\nspacing = 2.0\npoints = 33\nlevels = 2\n[grid.chains]\nfrom = 1\npoints = 21\n[initial_data]\nkind = \"stars\"\n[[initial_data.star]]\nrho_c = 1.28e-3\nposition = [14.0, 0.0, 0.0]\n[[initial_data.star]]\nrho_c = 1.28e-3\nposition = [-14.0, 0.0, 0.0]\n[evolution]\nt_end = 4.0\n[device]\nkind = \"gpu\"\n";
        let rf = parse(text).unwrap();
        let told = runner::fluid_card_bytes(&rf, Registry::builtin());
        let mut ft = runner::build_fluid_tree(&rf).unwrap();
        let base = tally::NOW.load(Relaxed);
        let mut g = numerical_relativity_gpu::fluid_tree::GpuFluidTree::new(&ft).unwrap();
        g.step(0.25).unwrap();
        let start = tally::NOW.load(Relaxed) - base;
        let mut x = 14.0;
        let mut peak = 0;
        while ft.tree.levels[1].len() > 1 && x > 1.0 {
            x -= 0.5;
            tally::PEAK.store(tally::NOW.load(Relaxed), Relaxed);
            RefinedFluidStepper::follow(&mut g, &mut ft, 1, FollowTarget::Punctures(&[[x, 0.0, 0.0], [-x, 0.0, 0.0]])).unwrap();
            peak = tally::PEAK.load(Relaxed) - base;
        }
        g.step(0.25).unwrap();
        let after = tally::NOW.load(Relaxed) - base;
        println!("star tree, old boxes freed first: {free_first}; foretold {:?}", told.iter().map(|(w, b)| format!("{w}: {:.1} MB", mb(*b))).collect::<Vec<_>>());
        println!("  held at the start {:.1} MB; at the merge at x = {x:.1} (level 2 now {:?}) up to {:.1} MB; after it {:.1} MB", mb(start), ft.tree.levels[1].iter().map(|b| b.grid.n()).collect::<Vec<_>>(), mb(peak), mb(after));
    }
}

/// What step `k` + 1 of a run costs: the run stopped after k + 1 steps less the run stopped after k.
fn count(tag: &str, text: &str, k: usize) {
    let rf = parse(text).unwrap();
    let go = |stop: usize| {
        let d = dir(&format!("count_{tag}_{stop}"));
        tally::take();
        runner::run_with(&rf, "x", &d, &[], &numerical_relativity_gpu::gpu_options().checkpoint_minutes(1e9).stop_after_steps(Some(stop)), |_| {}).unwrap();
        tally::take()
    };
    let (a, b) = (go(k), go(k + 1));
    println!("== {tag}: one coarse step (step {} of the run loop)", k + 1);
    let mut launches = 0;
    for (what, (n, bytes)) in &b {
        let (n0, b0) = a.get(what).copied().unwrap_or((0, 0));
        let (dn, db) = (*n as i64 - n0 as i64, *bytes as i64 - b0 as i64);
        if what.starts_with("launch ") {
            launches += dn;
        }
        if dn != 0 {
            println!("  {what}: {dn}{}", if db != 0 { format!(", {:.3} MB", db as f64 / 1e6) } else { String::new() });
        }
    }
    println!("  all launches: {launches}");
}

fn vacuum_levels(levels: usize, n: usize, more: &str) -> String {
    format!("format = 3\n[grid]\nspacing = 3.2\npoints = {n}\nlevels = {levels}\n[initial_data]\nkind = \"punctures\"\n[[initial_data.puncture]]\nmass = 1.0\nposition = [0.0125, 0.0125, 0.0125]\n[gauge]\ninitial = \"pre-collapsed\"\n[evolution]\nt_end = 80.0\n[device]\nkind = \"gpu\"\n{more}")
}

fn star_levels(levels: usize, n: usize, more: &str) -> String {
    format!("format = 3\n[grid]\nspacing = 16.0\npoints = {n}\nlevels = {levels}\n[initial_data]\nkind = \"tov\"\nk = 100.0\ngamma = 2.0\nrho_c = 1.28e-3\n[evolution]\nt_end = 400.0\n[device]\nkind = \"gpu\"\n{more}")
}

/// A card that is full at a regrid.
fn full() {
    let text = "format = 3\n[grid]\nspacing = 0.5\npoints = 33\nlevels = 3\n[grid.adaptive]\nevery = 1\ncriterion = \"chi_gradient\"\nthreshold = 0.02\nfrom = 2\nbuffer = 2\nmin_box = 9\nmax_box = 0\nmax_boxes = 8\nefficiency = 0.7\npuncture_points = 17\n[initial_data]\nkind = \"punctures\"\n[[initial_data.puncture]]\nmass = 1.0\nposition = [0.0625, 0.0625, 0.0625]\n[evolution]\nt_end = 1.0\n[checkpoint]\nkeep_last = true\n[device]\nkind = \"gpu\"\n[[observe]]\nkind = \"constraints\"\nevery = 0.25\n";
    let rf = parse(text).unwrap();
    let go = |tag: &str, limit: u64, free_first: bool, fresh: bool| {
        let d = Path::new(AREA).join(tag);
        if fresh {
            let _ = std::fs::remove_dir_all(&d);
        }
        tally::LIMIT.store(limit, Relaxed);
        tally::FREE_FIRST.store(free_first, Relaxed);
        tally::PEAK.store(tally::NOW.load(Relaxed), Relaxed);
        let base = tally::NOW.load(Relaxed);
        let mut log = Vec::new();
        // a checkpoint after every step
        let e = runner::run_with(&rf, "x", &d, &[], &numerical_relativity_gpu::gpu_options().checkpoint_minutes(0.0), |l| log.push(l.to_string()));
        tally::LIMIT.store(0, Relaxed);
        let peak = tally::PEAK.load(Relaxed) - base;
        println!("{tag}: limit {:.1} MB, freed first {free_first}: peak {:.1} MB: {}", mb(limit), mb(peak), match &e { Ok(()) => "ended".to_string(), Err(e) => format!("ERROR {e}") });
        for l in log.iter().filter(|l| l.contains("regrid") || l.contains("resuming") || l.contains("GPU") || l.contains("memory")) {
            println!("    log: {l}");
        }
        let mut files: Vec<String> = std::fs::read_dir(&d).map(|r| r.map(|f| f.unwrap().file_name().into_string().unwrap()).collect()).unwrap_or_default();
        files.sort();
        println!("    files: {files:?}");
        let out = numerical_relativity::run::output::RunOutput::read(&d.join("x.h5")).ok();
        (peak, out.as_ref().and_then(|o| o.series("constraints").map(|s| s.rows.clone())), out.and_then(|o| o.attr("result").map(|s| s.to_string())))
    };
    let (p, rows, _) = go("full_free", 0, false, true);
    let (q, rows2, _) = go("full_free_first", 0, true, true);
    println!("peak with old and new boxes together {:.1} MB, with the old ones freed first {:.1} MB; rows equal: {}", mb(p), mb(q), rows == rows2);
    let limit = (p + q) / 2;
    let (_, _, result) = go("full_limit", limit, false, true);
    println!("    result = {result:?}");
    let (_, _, result) = go("full_limit", limit, false, false);
    println!("    started again: result = {result:?}");
    let (_, rows3, result) = go("full_limit", limit, true, false);
    println!("    started again, old boxes freed first: result = {result:?}; rows equal to the free run's: {}", rows3 == rows);
}

/// A device function that returns NaN for one matter field, checked with `verify_matter`.
struct Bad(numerical_relativity::spacetime::matter::MaxwellCleaning);
use numerical_relativity::spacetime::matter::{Matter, MatterDerivs, MatterPoint, StressEnergy};
use numerical_relativity_gpu::GpuMatter;
impl Matter for Bad {
    fn name(&self) -> &str {
        "bad"
    }
    fn field_names(&self) -> &[&'static str] {
        self.0.field_names()
    }
    fn stress_energy(&self, p: &MatterPoint) -> StressEnergy {
        self.0.stress_energy(p)
    }
    fn rhs(&self, p: &MatterPoint, d: &MatterDerivs, out: &mut [f64]) {
        self.0.rhs(p, d, out)
    }
    fn radiative(&self, f: usize) -> (f64, f64) {
        self.0.radiative(f)
    }
}
impl GpuMatter for Bad {
    fn cuda_source(&self) -> String {
        let s = self.0.cuda_source();
        let t = s.replace("out[6] = ap", "out[6] = (p->alpha - p->alpha) / (p->alpha - p->alpha) + ap");
        assert_ne!(s, t);
        t
    }
}
fn nan() {
    let m = numerical_relativity::spacetime::matter::MaxwellCleaning::new(0.5);
    let n = 15;
    let mut g = numerical_relativity::spacetime::z4c_grid::Z4cGrid::new_with_matter(n, 0.1, numerical_relativity::spacetime::z4c_grid::Z4cBoundary::Sommerfeld, Arc::new(m));
    let nf = g.raw().len() / (n * n * n);
    for (q, v) in g.raw_mut().iter_mut().enumerate() {
        if q % nf >= nf - 8 {
            *v = 1e-3 * ((q % 97) as f64);
        }
    }
    let good = numerical_relativity_gpu::verify_matter(&m, &g, &Default::default(), 0.1).unwrap();
    let bad = numerical_relativity_gpu::verify_matter(&Bad(m), &g, &Default::default(), 0.1).unwrap();
    println!("verify_matter (largest difference, largest value): right device functions {good:?}; device function that returns NaN for one field {bad:?}");
}

#[allow(dead_code)]
#[path = "<REPO>/solver/tests/common/equality.rs"]
mod equality;

/// The card is full while two boxes become one: what is left.
fn merge_full() {
    let rf = parse(&vacuum_text(41, 41, 21, 2.4)).unwrap();
    let mut r = runner::build(&rf).unwrap();
    let base = tally::NOW.load(Relaxed);
    let mut g = numerical_relativity_gpu::refine_tree::GpuRefinedTree::new(&r).unwrap();
    g.step(0.2, &Default::default(), 0.1).unwrap();
    let limit = 250_000_000;
    tally::LIMIT.store(base + limit, Relaxed);
    let mut x = 2.4;
    let e = loop {
        x -= 0.2;
        if let Err(e) = g.follow(&mut r, 2, FollowTarget::Punctures(&[[x, 0.0, 0.0], [-x, 0.0, 0.0]])) {
            break e;
        }
        assert!(x > 0.5);
    };
    println!("a card with {:.0} MB: the merger at x = {x:.1} says: {e}; level 3 on the processor now {:?}", mb(limit), r.levels[2].iter().map(|b| b.grid.n()).collect::<Vec<_>>());
    drop(g);
    let mut g = numerical_relativity_gpu::refine_tree::GpuRefinedTree::new(&r).unwrap();
    let s = g.step(0.2, &Default::default(), 0.1);
    println!("  the same card, the old tree dropped and the processor's state uploaded: next step {s:?}, {:.1} MB held", mb(tally::NOW.load(Relaxed) - base));
    tally::LIMIT.store(0, Relaxed);
}

/// The card's memory of a generalized harmonic run before a box has moved and when boxes move.
fn gh_memory() {
    let text = equality::on_gpu(&equality::gh(false));
    for stop in [1, 3] {
        let d = dir("gh_memory");
        let base = tally::NOW.load(Relaxed);
        tally::PEAK.store(base, Relaxed);
        numerical_relativity::spacetime::gh::run::run_until(&text, "x", &d, &[], Some(Arc::new(numerical_relativity_gpu::gh::GhGpu)), 1e9, Some(stop), &mut |_| {}).unwrap();
        println!("generalized harmonic run file, {stop} step(s): at most {:.1} MB on the card", mb(tally::PEAK.load(Relaxed) - base));
    }
}

/// Every place in the crate that asks something of the card, once with an error there: is the error passed on?
fn inject(name: &str, go: &dyn Fn() -> Result<Vec<u64>, String>) {
    let reset = |at: i64| {
        tally::OPS.store(0, Relaxed);
        tally::FAIL_AT.store(at, Relaxed);
    };
    reset(-1);
    go().unwrap();
    tally::RECORD.store(true, Relaxed);
    reset(-1);
    let t = std::time::Instant::now();
    let right = go().unwrap();
    let one = t.elapsed().as_secs_f64();
    tally::RECORD.store(false, Relaxed);
    let sites = std::mem::take(&mut *tally::SITES.lock().unwrap());
    let mut first = std::collections::BTreeMap::new();
    for (k, s) in sites.iter().enumerate() {
        first.entry(*s).or_insert((k, 0)).1 += 1;
    }
    println!("== {name}: {} operations of the card from {} places, {one:.2} s a run", sites.len(), first.len());
    let (mut passed, mut other) = (0, 0);
    let mut kinds: std::collections::BTreeMap<String, Vec<String>> = Default::default();
    std::panic::set_hook(Box::new(|_| {}));
    for ((file, line, kind), (k, n)) in &first {
        reset(*k as i64);
        let r = std::panic::catch_unwind(std::panic::AssertUnwindSafe(go));
        reset(-1);
        let what = match r {
            Ok(Err(e)) if e.contains("injected") => {
                passed += 1;
                let of = e.split(|c: char| !c.is_alphanumeric()).next().unwrap().to_string();
                kinds.entry(of).or_default().push(format!("{}:{line} {kind}", file.rsplit('/').next().unwrap()));
                continue;
            }
            Ok(Err(e)) => format!("ends with another error: {e}"),
            Ok(Ok(v)) => format!("NOT PASSED ON; result {}", if v == right { "right" } else { "DIFFERS" }),
            Err(p) => format!("PANIC {}", p.downcast_ref::<String>().cloned().or(p.downcast_ref::<&str>().map(|s| s.to_string())).unwrap_or_default()),
        };
        other += 1;
        println!("  {}:{line} {kind} ({n} times): {what}", file.rsplit("gpu/").next().unwrap());
    }
    let _ = std::panic::take_hook();
    println!("  passed on as an error: {passed}; otherwise: {other}");
    for (k, v) in &kinds {
        println!("    as Error::{k}: {} places, e.g. {:?}", v.len(), v.iter().step_by((v.len() / 5).max(1)).collect::<Vec<_>>());
    }
}

fn by_run(tag: &str, text: String) -> Box<dyn Fn() -> Result<Vec<u64>, String>> {
    let rf = parse(&text).unwrap_or_else(|e| panic!("{tag}: {e}"));
    let tag = tag.to_string();
    Box::new(move || {
        let d = dir(&format!("inject_{tag}"));
        runner::run_with(&rf, "x", &d, &[], &numerical_relativity_gpu::gpu_options().checkpoint_minutes(1e9), |_| {}).map_err(|e| format!("{e:?}"))?;
        let o = numerical_relativity::run::output::RunOutput::read(&d.join("x.h5")).unwrap();
        Ok(["fluid", "constraints", "track"].iter().filter_map(|s| o.series(s)).flat_map(|s| s.rows.iter().flatten().map(|v| v.to_bits()).collect::<Vec<_>>()).collect())
    })
}

fn injections(which: &str) {
    let observe = "[[observe]]\nkind = \"fluid\"\nevery = 0.75\n[[observe]]\nkind = \"constraints\"\nevery = 0.75\n";
    let track = "[[observe]]\nkind = \"track\"\nevery = 0.375\n";
    let tree = "format = 3\n[grid]\nspacing = 1.5\npoints = 17\nlevels = 2\n[initial_data]\nkind = \"stars\"\n[[initial_data.star]]\nrho_c = 1.28e-3\nposition = [-1.0, 0.0, 0.0]\nvelocity = [0.4, 0.0, 0.0]\n[evolution]\nt_end = 0.75\n[checkpoint]\nkeep_last = true\n[device]\nkind = \"gpu\"\n";
    match which {
        "star-tree" => inject(which, &by_run(which, format!("{tree}{observe}{track}"))),
        "star-tree-ram" => inject(which, &by_run(which, format!("{tree}ram_expansion = \"auto\"\nmemory_budget_gb = 0.001\n{observe}{track}"))),
        "star" => inject(which, &by_run(which, format!("format = 3\n[grid]\nspacing = 1.0\npoints = 21\n[initial_data]\nkind = \"tov\"\nk = 100.0\ngamma = 2.0\nrho_c = 1.28e-3\n[evolution]\nt_end = 0.5\n[checkpoint]\nkeep_last = true\n[device]\nkind = \"gpu\"\n{observe}"))),
        "vacuum-run" => inject(which, &by_run(which, format!("{}{}{track}", vacuum_text(33, 33, 17, 2.4), "[checkpoint]\nkeep_last = true\n[[observe]]\nkind = \"constraints\"\nevery = 0.2\n"))),
        "vacuum-merge" => {
            let rf = parse(&vacuum_text(33, 33, 17, 2.4)).unwrap();
            inject(which, &|| {
                let s = |e: numerical_relativity::Error| format!("{e:?}");
                let mut r = runner::build(&rf).map_err(s)?;
                let mut g = numerical_relativity_gpu::refine_tree::GpuRefinedTree::new(&r).map_err(s)?;
                let mut x = 2.4;
                while r.levels[2].len() > 1 && x > 0.0 {
                    x -= 0.4;
                    g.follow(&mut r, 1, FollowTarget::Punctures(&[[x, 0.0, 0.0], [-x, 0.0, 0.0]])).map_err(s)?;
                }
                g.step(0.2, &Default::default(), 0.1).map_err(s)?;
                g.download_into(&mut r).map_err(s)?;
                Ok(r.levels.iter().flatten().flat_map(|n| n.grid.raw().iter().map(|v| v.to_bits()).collect::<Vec<_>>()).collect())
            })
        }
        "gh" => {
            let text = equality::on_gpu(&equality::gh(false));
            inject(which, &move || {
                let d = dir("inject_gh");
                numerical_relativity::spacetime::gh::run::run_until(&text, "x", &d, &[], Some(Arc::new(numerical_relativity_gpu::gh::GhGpu)), 1e9, Some(2), &mut |_| {}).map_err(|e| e.to_string())?;
                Ok(vec![])
            })
        }
        x => panic!("{x}?"),
    }
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    match a[0].as_str() {
        "need" => need(&a[1]),
        "merge-vacuum" => merge_vacuum(),
        "merge-star" => merge_star(),
        "count-vacuum" => count(&format!("vacuum_{}_{}", a[1], a[2]), &vacuum_levels(a[1].parse().unwrap(), a[2].parse().unwrap(), &a.get(3).cloned().unwrap_or_default().replace("\\n", "\n")), 2),
        "count-star" => count(&format!("star_{}_{}", a[1], a[2]), &star_levels(a[1].parse().unwrap(), a[2].parse().unwrap(), &a.get(3).cloned().unwrap_or_default().replace("\\n", "\n")), 2),
        "full" => full(),
        "nan" => nan(),
        "merge-full" => merge_full(),
        "gh-memory" => gh_memory(),
        "inject" => injections(&a[1]),
        x => panic!("{x}?"),
    }
}
