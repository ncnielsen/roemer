use super::*;
use crate::hydro::fluid_options::FluidOptions;

/// Two stars, one chain of boxes each (a small, short run): the run file parses, `check` describes the chains and
/// the fluid's memory, the boxes start on the stars, and the run gives the observers' columns.
const TWO_STARS: &str = r#"
format = 4
defaults = "0.16"
system = "fluid"
[grid]
spacing = 1.0
points = 41
levels = 2
[grid.chains]
first_level = 2
points = 21
[initial_data]
kind = "stars"
[[initial_data.star]]
rho_c = 1.28e-3
position = [-10.0, 0.0, 0.0]
velocity = [0.0, 0.05, 0.0]
k = 100.0
[[initial_data.star]]
rho_c = 1.28e-3
position = [10.0, 0.0, 0.0]
velocity = [0.0, -0.05, 0.0]
k = 100.0
[fluid.eos]
kind = "gamma_law"
gamma = 2.0
[fluid.atmosphere]
rho_atm = 1e-10
[evolution]
t_end = 1.0
cowling = true
[[observe]]
kind = "fluid"
every = 0.5
[[observe]]
kind = "track"
every = 0.5
[[observe]]
kind = "constraints"
every = 0.5
"#;

/// `check`'s layout after the merger holds at least the points of the box the tree really makes: two equal boxes that meet on
/// a diagonal of the orbital plane merge into a cube of (1 + √2) times their width, not of twice it (RefinedTree's merge has
/// made room for every orientation since 14 Dec 2026; the merger benchmark's 57³ boxes became one of 137³ where `check` said 113³).
#[test]
fn check_counts_the_merged_box_the_tree_makes() {
    use crate::mesh::refinement_tree::RefinedTree;
    use crate::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
    for (chain, common, hc) in [(57usize, 81usize, 0.375), (81, 113, 0.25), (109, 145, 0.1875)] {
        let text = format!("format = 4\ndefaults = \"0.16\"\nsystem = \"fluid\"\n[grid]\nspacing = {}\npoints = {common}\nlevels = 2\n[grid.chains]\nfirst_level = 2\npoints = {chain}\n[gauge]\neta = 2.0\n[evolution.damping]\nkappa1 = 0.02\n{}", 2.0 * hc, &TWO_STARS[TWO_STARS.find("[initial_data]").unwrap()..TWO_STARS.find("[evolution]").unwrap()]);
        let rf = crate::run::runfile::parse(&(text + "[evolution]\nt_end = 1.0\n")).unwrap();
        let said = crate::run::runner::grid_layout(&rf, 2, true)[1][0].0;
        // small boxes of the same shape: the size in cells is what counts, so the spacing is the only field that matters
        let hw = (chain - 1) as f64 / 2.0 * hc;
        let at = |s: f64| [s * hw, s * hw, 0.0];
        let cube = |n: usize, h: f64| Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
        let t = RefinedTree::new(vec![vec![(cube(common + 8, 2.0 * hc), [0.0; 3])], vec![(cube(chain, hc), at(-1.0)), (cube(chain, hc), at(1.0))]]).unwrap();
        assert_eq!(t.levels[1].len(), 1, "the boxes touch along the diagonal and merge");
        let made = t.levels[1][0].grid.n();
        println!("two boxes of {chain}³ meeting on a diagonal: {made}³, check says {said}³");
        assert_eq!(said, made);
    }
}

#[test]
fn two_stars_with_chains_from_a_run_file() {
    let rf = crate::run::runfile::parse(TWO_STARS).unwrap();
    assert!(refined_fluid_run(&rf));
    let d = describe(&rf);
    println!("{d}");
    assert!(d.contains("levels 2.. one box of 21³ per star") && d.contains("fluid on every box (cell-centred, refluxing at the level interfaces, Cowling)"), "{d}");
    // on the GPU, `check` also gives the card's memory
    let g = describe(&crate::run::runfile::parse(&format!("{TWO_STARS}[device]\nkind = \"gpu\"\n")).unwrap());
    println!("{g}");
    assert!(!d.contains("on the GPU") && g.contains("on the GPU about 0.49 GB of its memory at the start (0.09 GB of buffers, 0.40 GB the driver's context), 0.61 GB after the stars' finest boxes merge into one of 53³"), "{g}");
    // with RAM expansion `check` gives the plan at the start and after the merger, here for a budget too small even for
    // streaming every box, and for the card `check` assumes
    let expanded = |keys: &str| describe(&crate::run::runfile::parse(&format!("{TWO_STARS}[device]\nkind = \"gpu\"\nram_expansion = true{keys}\n")).unwrap());
    let o = expanded("\nmemory_budget_gb = 0.03");
    println!("{o}");
    assert!(o.contains("at the start with RAM expansion: levels 1–2 in host memory") && o.contains("more than the budget") && o.contains("after the merger with RAM expansion:") && o.contains("planned for the run file's memory_budget_gb"), "{o}");
    let fits = expanded("");
    assert!(fits.contains("at the start with RAM expansion: every box on the card, the work arrays pooled") && fits.contains("planned for a 24 GB card"), "{fits}");
    let ft = build_fluid_tree(&rf).unwrap();
    assert_eq!(ft.tree.levels.iter().map(|l| l.len()).collect::<Vec<_>>(), [1, 2]);
    assert_eq!(ft.tree.levels[1][0].origin, [-10.0, 0.0, 0.0]);
    // both stars are on the fine boxes: the density at their centres is the central density
    for x in [[-10.0, 0.0, 0.0], [10.0, 0.0, 0.0]] {
        assert!((ft.density_at(x) / 1.28e-3 - 1.0).abs() < 0.01, "{}", ft.density_at(x));
    }
    let dir = std::env::temp_dir().join(format!("nr_two_stars_{}", std::process::id()));
    run(&rf, "two", &dir, &[], |_| {}).unwrap();
    let o = RunOutput::read(&dir.join("two.h5")).unwrap();
    let _ = std::fs::remove_dir_all(&dir);
    let tr = o.series("track").unwrap();
    assert_eq!(tr.columns, ["t", "x1", "y1", "z1", "x2", "y2", "z2"]);
    let last = tr.rows.last().unwrap();
    println!("two stars: tracked at t = 1: {last:?}");
    // each star's centre near its start (Cowling: the boosted star moves through its frozen field only a little)
    assert!((last[1] + 10.0).abs() < 0.2 && (last[4] - 10.0).abs() < 0.2, "{last:?}");
    let f = o.series("fluid").unwrap();
    let (m0, m1) = (f.rows[0][3], f.rows.last().unwrap()[3]);
    assert!((m1 / m0 - 1.0).abs() < 1e-4, "rest mass {m0} → {m1}");
    // stars that overlap, or a star that does not fit, are refused
    let overlap = TWO_STARS.replace("position = [10.0, 0.0, 0.0]", "position = [-2.0, 0.0, 0.0]");
    assert!(run(&crate::run::runfile::parse(&overlap).unwrap(), "x", &dir, &[], |_| {}).unwrap_err().contains("overlap"));
    let outside = TWO_STARS.replace("position = [10.0, 0.0, 0.0]", "position = [15.0, 0.0, 0.0]");
    assert!(run(&crate::run::runfile::parse(&outside).unwrap(), "x", &dir, &[], |_| {}).unwrap_err().contains("does not fit"));
    let _ = std::fs::remove_dir_all(&dir);
}

/// The constraints of the finest level taken directly from a run's boxes: about the middle of the box that holds star 1,
/// or of the box at a given point, about that point; with the box's place and the number of points in the shell.
struct Direct(Option<[f64; 3]>);

/// The grid's centre in the runs of one star.
const ABOUT: [f64; 3] = [1.0, 0.0, 0.0];

impl crate::run::observer::StepObserver for Direct {
    fn observe(&mut self, cx: &mut crate::run::observer::ObserveCx) -> crate::Result<Option<Vec<f64>>> {
        let crate::run::system::SystemView::FluidTree(v) = cx.view else { unreachable!() };
        let l = v.ft.tree.levels.len() - 1;
        let at = self.0.unwrap_or(cx.shared.tracked[0]);
        let bi = v.ft.tree.levels[l].iter().position(|n| n.contains(at)).unwrap();
        let nd = &v.ft.tree.levels[l][bi];
        let (w, n) = ({ let f = &v.ft.fluids[l][bi]; f.at_points(&f.u) }, nd.grid.n());
        let src = move |ix: usize, iy: usize, iz: usize, sg: f64| {
            let w = w[(ix * n + iy) * n + iz];
            ((w[4] + w[0]) / sg, [w[1] / sg, w[2] / sg, w[3] / sg])
        };
        let about = self.0.map_or([0.0; 3], |c| std::array::from_fn(|a| c[a] - nd.origin[a]));
        let c = nd.grid.constraints_in_shell_with(about, 0.0, 0.8 * nd.half_width(), Some(&src));
        Ok(Some(vec![cx.t, c.hamiltonian_rms, c.momentum_rms, nd.origin[1], c.points as f64]))
    }
}

/// Run `text` (to t = 4, `constraints` every 0.5 on the finest level) straight through and stopped at step 9 and resumed:
/// every row of `constraints` is that of [`Direct`] about `about`, to the last bit. Returns how far the box moved along
/// y, and the log.
fn shell_against_direct(tag: &str, text: &str, about: Option<[f64; 3]>) -> (f64, Vec<String>) {
    use crate::run::registry::{BuiltObserver, ObserverEntry, Registry};
    let mut reg = Registry::builtin().clone();
    fn built(at: Option<[f64; 3]>) -> crate::Result<BuiltObserver> {
        Ok(BuiltObserver::of_steps(["t", "H", "M", "y", "points"].map(String::from).to_vec(), Direct(at)))
    }
    assert!(about.is_none_or(|c| c == ABOUT));
    reg.as_owner("test", |r| r.observer(if about.is_some() { ObserverEntry::new("direct", |_| built(Some(ABOUT))) } else { ObserverEntry::new("direct", |_| built(None)) }.systems(&[crate::run::SystemKind::FluidTree]))).unwrap();
    let reg = std::sync::Arc::new(reg);
    let rf = crate::run::runfile::parse_with(&format!("{text}[[observe]]\nkind = \"test:direct\"\nevery = 0.5\n"), &reg).unwrap();
    let dir = std::env::temp_dir().join(format!("nr_shell_{tag}_{}", std::process::id()));
    let mut log = Vec::new();
    let mut go = |d: &str, stop: Option<usize>| run_with(&rf, "star", &dir.join(d), &[], &RunOptions::default().checkpoint_minutes(1e9).stop_after_steps(stop).registry(reg.clone()), |l| log.push(l.to_string())).unwrap();
    go("a", None);
    go("b", Some(9));
    go("b", None);
    let read = |d: &str| RunOutput::read(&dir.join(d).join("star.h5")).unwrap();
    let (a, b) = (read("a"), read("b"));
    let (rows, direct) = (&a.series("constraints").unwrap().rows, &a.series("test:direct").unwrap().rows);
    println!("{tag}: {rows:?}\n{direct:?}");
    assert_eq!((rows.len(), direct.len()), (9, 9));
    for (r, d) in rows.iter().zip(direct) {
        assert!(r[1] > 0.0 && r[2] > 0.0 && d[4] > 0.0 && r[..] == d[..3], "{r:?} vs {d:?}");
    }
    assert_eq!(rows, &b.series("constraints").unwrap().rows, "resumed");
    std::fs::remove_dir_all(&dir).ok();
    (direct.last().unwrap()[3] - direct[0][3], log)
}

/// The `constraints` shell of two stars with a box each lies about star 1's box and moves with it (it lay about the grid's
/// centre, where neither box has a point).
#[test]
fn the_constraint_shell_of_two_stars_moves_with_the_first() {
    let text = TWO_STARS.replace("0.05, 0.0]", "0.3, 0.0]").replace("cowling = true\n", "[evolution.damping]\nkappa1 = 0.02\n[gauge]\neta = 2.0\n").replace("t_end = 1.0", "t_end = 4.0");
    let (moved, log) = shell_against_direct("two", &text, None);
    assert!(log.iter().any(|l| l.contains("the shell lies about the middle of star 1's box")) && !log.iter().any(|l| l.contains("NaN")), "{log:?}");
    assert!(moved.abs() >= 1.0, "the box did not move");
}

/// So does the shell of one star whose box follows it, with `follow` and with a chain of its own; that of a star whose
/// boxes stand still lies about the grid's centre.
#[test]
fn the_constraint_shell_of_one_star_moves_with_its_box() {
    let one = |grid: &str| format!("format = 4\ndefaults = \"0.16\"\nsystem = \"fluid\"\n[grid]\nspacing = 1.0\npoints = 41\nlevels = 2\ncentre = [1.0, 0.0, 0.0]\n{grid}\n[initial_data]\nkind = \"stars\"\n[[initial_data.star]]\nrho_c = 1.28e-3\nposition = [0.0, 0.0, 0.0]\nvelocity = [0.0, 0.3, 0.0]\nk = 100.0\n[fluid.eos]\nkind = \"gamma_law\"\ngamma = 2.0\n[fluid.atmosphere]\nrho_atm = 1e-10\n[gauge]\neta = 2.0\n[evolution]\nt_end = 4.0\n[evolution.damping]\nkappa1 = 0.02\n[[observe]]\nkind = \"constraints\"\nevery = 0.5\n");
    let (moved, log) = shell_against_direct("follow", &one("[grid.follow]\nbody = 1"), None);
    assert!(log.iter().any(|l| l.contains("the box of level 2 follows the star")), "{log:?}");
    assert!(moved.abs() >= 1.0, "the box did not move");
    let (moved, _) = shell_against_direct("chain", &one("[grid.chains]\nfirst_level = 2\npoints = 41"), None);
    assert!(moved.abs() >= 1.0, "the box did not move");
    let (moved, log) = shell_against_direct("still", &one(""), Some(ABOUT));
    assert!(moved == 0.0 && !log.iter().any(|l| l.contains("follows the star")), "{log:?}");
}

/// Test 5: a refined fluid run (a TOV star on two levels, coupled to Z4c, the finer box following it) stopped
/// with a checkpoint and resumed gives the same output as the run straight through, computationally equivalent,
/// identical to the last bit (the series and the 3D output files).
#[test]
fn a_refined_star_stops_and_resumes_bit_for_bit() {
    let text = r#"
format = 4
defaults = "0.16"
system = "fluid"
[grid]
spacing = 1.0
points = 25
levels = 2
[grid.follow]
body = 1
[initial_data]
kind = "tov"
rho_c = 1.28e-3
k = 100.0
[fluid.eos]
kind = "gamma_law"
gamma = 2.0
[fluid.atmosphere]
rho_atm = 1e-10
[gauge]
eta = 2.0
[evolution]
t_end = 1.5
[evolution.damping]
kappa1 = 0.02
[[observe]]
kind = "fluid"
every = 0.25
[[observe]]
kind = "constraints"
every = 0.5
r_out = 4.0
[[observe]]
kind = "fields"
every = 0.75
fields = ["rho", "alpha", "H"]
"#;
    let rf = crate::run::runfile::parse(text).unwrap();
    let base = std::env::temp_dir().join(format!("nr_refined_star_{}", std::process::id()));
    let (a, b) = (base.join("straight"), base.join("resumed"));
    run(&rf, "star", &a, &[], |_| {}).unwrap();
    // stopped at step 3 by one program, at step 5 by a second (the first checkpoint kept as .prev), finished by a third
    let prog = |v: &'static str| [("version", v), ("git_commit", "c0ffee")];
    run_with(&rf, "star", &b, &prog("OLD"), &RunOptions { checkpoint_minutes: Some(1e9), stop_after_steps: Some(3), ..Default::default() }, |_| {}).unwrap();
    assert!(b.join("checkpoints/star.ckpt").exists());
    assert!(!b.join("checkpoints/star.ckpt.prev").exists());
    run_with(&rf, "star", &b, &prog("MID"), &RunOptions { checkpoint_minutes: Some(1e9), stop_after_steps: Some(5), ..Default::default() }, |_| {}).unwrap();
    assert!(b.join("checkpoints/star.ckpt.prev").exists(), "the checkpoint before is kept");
    run(&rf, "star", &b, &prog("NEW"), |_| {}).unwrap();
    assert!(!b.join("checkpoints/star.ckpt").exists() && !b.join("checkpoints/star.ckpt.prev").exists(), "removed at the end");
    let (oa, ob) = (RunOutput::read(&a.join("star.h5")).unwrap(), RunOutput::read(&b.join("star.h5")).unwrap());
    // the run's starter in `version`, each program that resumed it in `resumed_by`
    assert_eq!(ob.attr("version"), Some("OLD"));
    let by = ob.attr(crate::run::runner::RESUMED_BY).unwrap();
    println!("resumed_by: {by}");
    assert!(by.starts_with("version MID (git c0ffee) at ") && by.contains("from t = 0.75; version NEW (git c0ffee) at ") && by.ends_with("from t = 1.25"), "{by}");
    for name in ["fluid", "constraints", "fluid_interventions"] {
        let (sa, sb) = (oa.series(name).unwrap(), ob.series(name).unwrap());
        assert_eq!(sa.rows.len(), sb.rows.len());
        for (ra, rb) in sa.rows.iter().zip(&sb.rows) {
            assert!(ra.iter().zip(rb).all(|(x, y)| x.to_bits() == y.to_bits()), "{name}: {ra:?} vs {rb:?}");
        }
    }
    for f in ["star_fields.xmf", "star_fields/000000.h5", "star_fields/000001.h5", "star_fields/000002.h5"] {
        assert_eq!(std::fs::read(a.join(f)).unwrap(), std::fs::read(b.join(f)).unwrap(), "{f}");
    }
    // the rest-mass budget's rows (a following box, coupled): the remainder at round-off
    let fi = oa.series("fluid_interventions").unwrap();
    assert_eq!(fi.columns, crate::hydro::fluid_budget::columns());
    assert_eq!(fi.rows.len(), oa.series("fluid").unwrap().rows.len());
    for r in &fi.rows {
        assert!(r.last().unwrap().abs() < 1e-13 * r[1], "remainder {r:?}");
    }
    println!("budget rows: {:?}", fi.rows.last().unwrap());
    let fl = oa.series("fluid").unwrap();
    println!("refined star (2 levels, coupled): rho_c {:.6e} → {:.6e}, rest mass {:.6} → {:.6}", fl.rows[0][1], fl.rows.last().unwrap()[1], fl.rows[0][3], fl.rows.last().unwrap()[3]);
    assert!((fl.rows.last().unwrap()[1] / fl.rows[0][1] - 1.0).abs() < 0.02);
    std::fs::remove_dir_all(&base).ok();
}

/// What a refined star's log and checkpoints must not leave unsaid: a run that was on several cards for a time says
/// since when it counts the ghost cells that fall back; an excised radius that cannot be read is refused; a checkpoint
/// of another value is recognised from its `.prev` when the newest file is damaged; a star in which no
/// matter is found is named.
#[test]
fn a_refined_star_leaves_nothing_unsaid() {
    use crate::run::checkpoint::{read, save, Section};
    let file = |more: &str, atm: f64| {
        let text = format!("format = 4\ndefaults = \"0.16\"\nsystem = \"fluid\"\n[grid]\nspacing = 1.0\npoints = 21\nlevels = 2\n[initial_data]\nkind = \"tov\"\nrho_c = 1.28e-3\nk = 100.0\n[fluid.atmosphere]\nrho_atm = {atm:e}\n{more}[fluid.eos]\nkind = \"gamma_law\"\ngamma = 2.0\n[evolution]\nt_end = 1.0\ncowling = true\n[[observe]]\nkind = \"track\"\nevery = 0.5\n");
        crate::run::runfile::parse(&text).unwrap()
    };
    let (rf, old) = (file("", 1e-10), file("failed_recovery = \"atmosphere\"\n", 1e-10));
    let base = std::env::temp_dir().join(format!("nr_unsaid_{}", std::process::id()));
    let go = |rf: &crate::run::runfile::RunFile, dir: &str, stop: Option<usize>| {
        let mut log = Vec::new();
        let r = run_with(rf, "star", &base.join(dir), &[], &RunOptions { checkpoint_minutes: Some(1e9), stop_after_steps: stop, ..Default::default() }, |l| log.push(l.to_string()));
        (r, log)
    };
    let end = |log: &[String]| log.iter().find(|l| l.contains(": fall-back to t = ")).cloned().unwrap_or_default();
    // straight through: nothing about cards, no star lost
    let (r, log) = go(&rf, "straight", None);
    r.unwrap();
    assert!(!end(&log).is_empty() && !end(&log).contains("several cards") && !log.iter().any(|l| l.contains("is not found")), "{log:?}");
    let ck = |dir: &str| base.join(dir).join("checkpoints/star.ckpt");
    let with = |dir: &str, section: Section| {
        go(&rf, dir, Some(2)).0.unwrap();
        let mut c = read(&ck(dir), &|_| true).unwrap();
        c.sections.retain(|s| s.name != section.name);
        c.sections.push(section);
        save(&c, &ck(dir)).unwrap();
    };
    // the checkpoint of a run on several cards; resumed twice on the processor: the time stays
    with("cards", Section::f64("fluid.fall_back_uncounted", 1, Vec::new()));
    go(&rf, "cards", Some(3)).0.unwrap();
    let (r, log) = go(&rf, "cards", None);
    r.unwrap();
    assert!(end(&log).contains("since t = 0.500 (before, on several cards, the ghost cells were not counted)"), "{log:?}");
    // the excised radius cannot be read (one that is not a number is not even written)
    for (version, v) in [(2, vec![0.5, 0.0, 0.0]), (1, vec![])] {
        std::fs::remove_dir_all(base.join("excision")).ok();
        with("excision", Section::f64("controller/excision", version, v));
        let e = go(&rf, "excision", None).0.unwrap_err();
        assert!(e.contains("controller/excision is missing or damaged"), "{e}");
    }
    // the newest checkpoint damaged: the one before it is read, and refused with another value of a key, which is named
    go(&old, "default", Some(2)).0.unwrap();
    go(&old, "default", Some(3)).0.unwrap();
    std::fs::write(ck("default"), b"not a checkpoint").unwrap();
    let e = go(&rf, "default", None).0.unwrap_err().to_string();
    assert!(e.contains("star.ckpt.prev") && e.contains("[fluid.atmosphere] failed_recovery was \"atmosphere\""), "{e}");
    go(&old, "default", None).0.unwrap();
    // an atmosphere so dense that no matter counts as the star's
    let (r, log) = go(&file("", 2.56e-5), "lost", None);
    r.unwrap();
    let lost: Vec<&String> = log.iter().filter(|l| l.contains("is not found")).collect();
    assert!(lost.len() == 1 && lost[0].contains("t = 0.250: star 1 is not found: no matter above 2.6e-3 lies within"), "{log:?}");
    std::fs::remove_dir_all(&base).ok();
}

/// Branching (`roemer run --from`): a TOV star on two levels, coupled, following box, with tracers, stopped at
/// step 3 (t = 0.75) with a checkpoint. A branch with the same run file writes, from the checkpoint's time on, the
/// straight run's rows, computationally equivalent (the tracers restored); a branch with another dissipation and
/// Courant factor runs (its steps counted from the checkpoint's time, also across its own stop and resume); a new
/// observer starts at the checkpoint's time and new tracers are placed there; another grid is refused.
#[test]
fn a_branch_from_a_checkpoint() {
    let text = r#"
format = 4
defaults = "0.16"
system = "fluid"
[grid]
spacing = 1.0
points = 25
levels = 2
[grid.follow]
body = 1
[initial_data]
kind = "tov"
rho_c = 1.28e-3
k = 100.0
[fluid.eos]
kind = "gamma_law"
gamma = 2.0
[fluid.atmosphere]
rho_atm = 1e-10
[gauge]
eta = 2.0
[evolution]
t_end = 1.5
[evolution.damping]
kappa1 = 0.02
[[observe]]
kind = "fluid"
every = 0.25
[[observe]]
kind = "constraints"
every = 0.5
r_out = 4.0
[[observe]]
kind = "tracers"
every = 0.25
count = 6
"#;
    let rf = crate::run::runfile::parse(text).unwrap();
    let base = std::env::temp_dir().join(format!("nr_branch_{}", std::process::id()));
    let (a, b) = (base.join("straight"), base.join("stopped"));
    run(&rf, "star", &a, &[], |_| {}).unwrap();
    run_with(&rf, "star", &b, &[], &RunOptions { checkpoint_minutes: Some(1e9), stop_after_steps: Some(3), ..Default::default() }, |_| {}).unwrap();
    let ck = base.join("star_t0.75.ckpt");
    std::fs::rename(b.join("checkpoints/star.ckpt"), &ck).unwrap();
    let from = RunOptions { branch_from: Some(ck.clone()), ..Default::default() };
    let bits = |r: &[f64]| r.iter().map(|v| v.to_bits()).collect::<Vec<_>>();
    // the same run file: the straight run's rows from t = 0.75 on, bit for bit
    let same = base.join("same");
    run_with(&rf, "star", &same, &[("run_file", text)], &from, |l| println!("{l}")).unwrap();
    let (oa, os) = (RunOutput::read(&a.join("star.h5")).unwrap(), RunOutput::read(&same.join("star.h5")).unwrap());
    let mut compared = 0;
    for name in ["fluid", "constraints", "tracers", "tracers_0001", "tracers_0006"] {
        let after: Vec<&Vec<f64>> = oa.series(name).unwrap().rows.iter().filter(|r| r[0] >= 0.75 - 1e-9).collect();
        let rows = &os.series(name).unwrap().rows;
        assert_eq!(after.len(), rows.len(), "{name}");
        assert!(!rows.is_empty(), "{name}");
        for (x, y) in after.iter().zip(rows) {
            assert_eq!(bits(x), bits(y), "{name}: {x:?} vs {y:?}");
            compared += 1;
        }
    }
    assert_eq!(os.attr("branch_time"), Some("0.75"));
    assert!(os.attr("branch_from").unwrap().ends_with("star_t0.75.ckpt"));
    assert_eq!(os.attr("branch_observers_continued"), Some("1, 2, 3"));
    assert!(os.attr("branch_original_run_file").unwrap().contains("[grid] spacing = 1.0"), "no run_file attribute in the original: its settings");
    assert!(os.attr("branch_t0").is_none());
    // other numerics: dissipation 0.3, Courant 0.2 (dt = 0.2: steps from t = 0.75), fluid observed every 0.75 (new: at the
    // multiples of 0.75 from the branch time on: 0.75 and the first step past 1.5),
    // the tracers integrated every second step (new: placed at the branch's time); stopped and resumed on the way
    let other = text.replace("t_end = 1.5", "t_end = 1.55\ndissipation = 0.3\ncourant = 0.2").replace("every = 0.25\n[[observe]]\nkind = \"constraints\"", "every = 0.75\n[[observe]]\nkind = \"constraints\"").replace("count = 6", "count = 6\nintegrate_every_steps = 2");
    let rf2 = crate::run::runfile::parse(&other).unwrap();
    let br = base.join("other");
    run_with(&rf2, "star", &br, &[], &RunOptions { checkpoint_minutes: Some(1e9), stop_after_steps: Some(2), ..from.clone() }, |_| {}).unwrap();
    assert!(br.join("checkpoints/star.ckpt").exists());
    run_with(&rf2, "star", &br, &[], &from, |l| println!("{l}")).unwrap();
    let ob = RunOutput::read(&br.join("star.h5")).unwrap();
    assert_eq!(ob.attr("branch_t0"), Some("0.75"));
    assert_eq!(ob.attr("branch_observers_continued"), Some("2"));
    let fl = &ob.series("fluid").unwrap().rows;
    let ts: Vec<f64> = fl.iter().map(|r| r[0]).collect();
    println!("branch with dissipation 0.3, courant 0.2: fluid at {ts:?}");
    assert_eq!(ts.len(), 2);
    assert!((ts[0] - 0.75).abs() < 1e-12 && (ts[1] - 1.55).abs() < 1e-9, "{ts:?}");
    let cs = &ob.series("constraints").unwrap().rows;
    assert!((cs[0][0] - 1.15).abs() < 1e-9, "{cs:?}");
    assert!(ob.attr("result").unwrap().starts_with("completed"));
    let straight_at = |t: f64| oa.series("fluid").unwrap().rows.iter().find(|r| (r[0] - t).abs() < 1e-9).unwrap().clone();
    assert_eq!(bits(&fl[0]), bits(&straight_at(0.75)), "the state at the branch time is the checkpoint's");
    assert!(ob.series("tracers").unwrap().rows.iter().all(|r| r[1] == 6.0), "six tracers placed at the branch");
    assert_eq!(ob.series("tracers").unwrap().rows[0][0], 0.75);
    // another grid: refused, naming what differs
    let grid = crate::run::runfile::parse(&text.replace("points = 25", "points = 29")).unwrap();
    let e = run_with(&grid, "star", &base.join("grid"), &[], &from, |_| {}).unwrap_err();
    println!("{e}");
    assert!(e.contains("cannot branch from this checkpoint: [grid] points was 25 and is 29"), "{e}");
    println!("branch: {compared} rows equal the straight run's from t = 0.75; dissipation/Courant branch ran to t = 1.55");
    std::fs::remove_dir_all(&base).ok();
}

/// The run file of the ignored test `a_refined_collapse_continues_past_horizon_formation` (parsed by a quick test, so that it cannot rot unseen).
const REFINED_COLLAPSE_RUN: &str = r#"
format = 4
defaults = "0.16"
system = "fluid"
[grid]
spacing = 0.5
points = 25
levels = 3
[initial_data]
kind = "tov"
k = 100.0
rho_c = 7.993e-3
radial_velocity = -0.15
[fluid.atmosphere]
rho_atm = 1e-10
[fluid.eos]
kind = "gamma_law"
gamma = 2.0
[gauge]
eta = 2.0
[evolution]
t_end = 45.0
[evolution.damping]
kappa1 = 0.02
[[observe]]
kind = "fluid"
every = 1.0
[[observe]]
kind = "horizon"
every = 1.0
r0 = 0.5
level = 2
"#;

/// Test 6: a refined collapse to a black hole (the unstable star U0 with an inward kick 0.15·r/R, three levels down
/// to h = 0.125, coupled to Z4c): the horizon forms (t = 26 on 14 Dec 2026), the hydro-excision acts inside it, and
/// the run goes on past it with the black hole's mass settling (M_irr 1.487 at t = 45; the one-level run with the
/// kick 0.05 at h = 0.25 settles at 1.4735) and the matter outside the horizon falling in (1.5e-3 left at t = 45, of
/// a rest mass of 1.54). The kick 0.05 of the one-level test does not collapse this star on this grid by t = 55 (it
/// bounces at t ≈ 21: the star's surface lies on the coarse level, h = 0.5). About seven minutes with 6 threads.
#[test]
#[ignore = "about seven minutes; run with --ignored"]
fn a_refined_collapse_continues_past_horizon_formation() {
    let text = REFINED_COLLAPSE_RUN;
    let rf = crate::run::runfile::parse(text).unwrap();
    println!("{}", describe(&rf));
    let dir = std::env::temp_dir().join(format!("nr_refined_collapse_{}", std::process::id()));
    let mut log = Vec::new();
    let r = run(&rf, "collapse", &dir, &[], |l| {
        println!("{l}");
        log.push(l.to_string())
    });
    let o = RunOutput::read(&dir.join("collapse.h5")).unwrap();
    let _ = std::fs::remove_dir_all(&dir);
    for (h, f) in o.series("horizon").unwrap().rows.iter().zip(&o.series("fluid").unwrap().rows) {
        println!("t = {}: rho_c {:.4e}, alpha_c {:.4}, rest mass {:.5}; horizon M_irr {:.5}, radius {:.4}", f[0], f[1], f[4], f[3], h[1], h[2]);
    }
    r.unwrap();
    assert_eq!(o.attr("result"), Some("completed to t = 45"));
    let note = o.attr("fluid_excision").expect("the excision acted");
    println!("{note}");
    let hz = &o.series("horizon").unwrap().rows;
    let first = hz.iter().find(|r| r[1].is_finite()).expect("a horizon forms");
    let last = hz.last().unwrap();
    let fl = &o.series("fluid").unwrap().rows;
    println!("refined collapse: horizon first at t = {} (M_irr {:.5}), at t = {}: M_irr {:.5}, rest mass outside {:.3e}; rest mass {:.5} → {:.5}", first[0], first[1], last[0], last[1], last[4], fl[0][3], fl.last().unwrap()[3]);
    assert!(last[1].is_finite() && last[1] > 1.3 && last[1] < 1.6, "M_irr at the end: {}", last[1]);
    assert!(last[4] < 3e-3, "rest mass outside the horizon {}", last[4]);
}

/// The refined collapse of test 6 with the coarse levels of a merger (roadmap 0.9 benchmark, the coarse run that
/// stopped at t = 4782): four levels of 33 points (h = 2 down to 0.25), so that the two coarse levels see the
/// collapsing core as a cell or two, WENO-Z, HLLC and the limiter, Kreiss–Oliger 0.5, and the horizon searched
/// only every 8 (as the merger's every 24 for a remnant twice as heavy). `fast_below_lapse` 0 is the search of the
/// releases before (every 8 whatever the lapse); the default searches every 2 once the central lapse is below 0.3.
fn coarse_collapse(fast: Option<f64>, t_end: f64) -> String {
    let fast = fast.map_or(String::new(), |f| format!("fast_below_lapse = {f}\n"));
    format!(
        r#"
format = 4
defaults = "0.16"
system = "fluid"
[grid]
spacing = 2.0
points = 33
levels = 4
[initial_data]
kind = "tov"
k = 100.0
rho_c = 7.993e-3
radial_velocity = -0.15
[gauge]
eta = 2.0
[evolution]
t_end = {t_end}
dissipation = 0.5
[evolution.damping]
kappa1 = 0.02
[fluid]
reconstruction = "wenoz"
riemann = "hllc"
positivity = true
[fluid.atmosphere]
rho_atm = 1e-10
[fluid.eos]
kind = "gamma_law"
gamma = 2.0
[[observe]]
kind = "fluid"
every = 1.0
[[observe]]
kind = "horizon"
every = 8.0
r0 = 0.5
{fast}"#
    )
}

/// Test 7: the collapse with coarse levels (see [`coarse_collapse`]) goes through the horizon's formation: the
/// coarse levels' failed recoveries in cells under the finer boxes are reset and counted instead of stopping the
/// run (each one stopped it before: with them switched off the run stops at t = 24.5 with NaN in a cell of level 0
/// next to the core, lapse 0.67, as the benchmark did), the horizon is found soon after it forms (t = 22 against 24
/// with the search every 8) and the excision acts. About 35 minutes with 3 threads (both cadences).
#[test]
#[ignore = "about 35 minutes; run with --ignored"]
fn a_collapse_with_coarse_levels_goes_through() {
    for fast in [Some(0.0), None] {
        let rf = crate::run::runfile::parse(&coarse_collapse(fast, 45.0)).unwrap();
        let dir = std::env::temp_dir().join(format!("nr_coarse_collapse_{}_{}", fast.is_some(), std::process::id()));
        let r = run(&rf, "collapse", &dir, &[], |l| println!("{l}"));
        let o = RunOutput::read(&dir.join("collapse.h5")).unwrap();
        let _ = std::fs::remove_dir_all(&dir);
        let hz = &o.series("horizon").unwrap().rows;
        let first = hz.iter().find(|r| r[1].is_finite()).map(|r| (r[0], r[1]));
        let fl = &o.series("fluid").unwrap().rows;
        let at = |t: f64| fl.iter().find(|r| r[0] >= t).map(|r| r[4]).unwrap_or(f64::NAN);
        println!(
            "coarse collapse, fast_below_lapse {fast:?}: {:?}; horizon first {first:?}; α_c at t = 20, 24, 26: {:.3}, {:.3}, {:.3}; {}; {}",
            r,
            at(20.0),
            at(24.0),
            at(26.0),
            o.attr("covered_resets").unwrap_or("no covered resets"),
            o.attr("fluid_excision").unwrap_or("no excision")
        );
        if fast.is_none() {
            r.unwrap();
            assert_eq!(o.attr("result"), Some("completed to t = 45"));
            assert!(o.attr("fluid_excision").is_some());
            assert!(hz.last().unwrap()[1] > 1.3, "M_irr at the end {}", hz.last().unwrap()[1]);
        }
    }
}

/// The run files of this module's ignored tests (`--ignored`, minutes each) are accepted as they are: read and
/// checked as `roemer check` does (review 1.4: `coarse_collapse` kept its fluid keys under `[evolution]` after they
/// moved to `[fluid]`, so its test could not start, unseen because it is ignored).
#[test]
fn the_ignored_tests_run_files_are_accepted() {
    let texts = [REFINED_COLLAPSE_RUN.to_string(), coarse_collapse(Some(0.0), 45.0), coarse_collapse(None, 45.0)];
    for text in &texts {
        let rf = crate::run::runfile::parse(text).unwrap_or_else(|e| panic!("{e}\n{text}"));
        check_layout(&rf).unwrap_or_else(|e| panic!("{e}\n{text}"));
    }
}

/// The horizons' centres travel in the output attribute `horizon_centres` (so in checkpoints), computationally
/// equivalent; a value of another length (an older checkpoint, other observers) is not used.
#[test]
fn horizon_centres_round_trip() {
    let c: Vec<[f64; 3]> = vec![[0.1 + 1e-17, -0.75000000000000011, 1.0 / 3.0], [0.0, 0.0, 0.0]];
    let s = c.iter().map(|c| format!("{:?} {:?} {:?}", c[0], c[1], c[2])).collect::<Vec<_>>().join("; ");
    let back = super::parse_centres(&s, 2).unwrap();
    assert!(back.iter().flatten().zip(c.iter().flatten()).all(|(a, b)| a.to_bits() == b.to_bits()));
    assert!(super::parse_centres(&s, 3).is_none());
    assert!(super::parse_centres("1 2", 1).is_none());
}

/// Once a horizon exists the boxes follow its centroid (review 1.12): the tracked star nearest to it is replaced by
/// it, the others kept; without a horizon the stars' centres as before.
#[test]
fn the_boxes_follow_the_horizon_once_there_is_one() {
    let tracked = [[-3.0, 0.5, 0.0], [2.0, -0.5, 0.0]];
    assert_eq!(follow_targets(&tracked, None), tracked.to_vec());
    assert_eq!(follow_targets(&tracked, Some([1.0, 0.2, 0.0])), vec![[-3.0, 0.5, 0.0], [1.0, 0.2, 0.0]]);
    assert_eq!(follow_targets(&tracked[..1], Some([0.0; 3])), vec![[0.0; 3]]);
    assert!(follow_targets(&[], Some([0.0; 3])).is_empty());
}

/// A TOV star from a tabulated EOS through a run file (roadmap 0.10): `[fluid.eos] kind = "tabulated"` with a
/// synthetic table written in the stellarcollapse.org layout; the keys are checked (the table read, densities and
/// temperatures against its range, the polytrope's keys refused alongside, LORENE and the XCTS star refused), one
/// level runs on the cell-centred fluid too, and the run gives finite columns and stays near equilibrium.
#[test]
fn a_table_star_from_a_run_file() {
    use crate::hydro::eos::tabulated::{model::IdealModel, synthetic};
    let dir = std::env::temp_dir().join(format!("nr_table_star_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let table = dir.join("synthetic.h5");
    synthetic(IdealModel { k: 100.0, gamma_c: 2.0, gamma_th: 1.75, a: 1e-3 }, [121, 31, 21], 1e-3).write_stellarcollapse(&table, 0.0).unwrap();
    let text = format!(
        r#"
format = 4
defaults = "0.16"
system = "fluid"
[grid]
spacing = 0.8
points = 29
[initial_data]
kind = "tov"
rho_c = 1.28e-3
[fluid.eos]
kind = "tabulated"
table = "{}"
cold_temperature_mev = 0.001
atm_temperature_mev = 0.001
[fluid.atmosphere]
rho_atm = 1e-10
[evolution]
t_end = 2.0
cowling = true
[[observe]]
kind = "fluid"
every = 0.4
"#,
        table.display()
    );
    let rf = crate::run::runfile::parse(&text).unwrap();
    assert!(refined_fluid_run(&rf), "a table runs on the cell-centred fluid, also on one level");
    let eos = rf.initial_data.fluid_eos().unwrap();
    assert!(eos.is_tabulated());
    println!("{}", eos.describe());
    for (bad, want) in [
        (text.replace("rho_c = 1.28e-3", "rho_c = 1.28e-3\nk = 100.0"), "[initial_data] k is K of a star of p = K ρ^Γ: leave it out"),
        (text.replace("rho_atm = 1e-10", "rho_atm = 1e-16"), "below the table's lowest density"),
        (text.replace("rho_c = 1.28e-3", "rho_c = 0.5"), "above the table's highest density"),
        (text.replace("cold_temperature_mev = 0.001", "cold_temperature_mev = 1000.0"), "outside the table"),
        (text.replace("kind = \"tabulated\"", "kind = \"sly\""), "kind = \"sly\": use \"gamma_law\", \"piecewise\""),
    ] {
        let e = crate::run::runfile::parse(&bad).unwrap_err();
        assert!(e.contains(want), "{e}");
    }
    // (a table that is not here is no error of the run file: the run says so)
    let missing = crate::run::runfile::parse(&text.replace("synthetic.h5", "missing.h5")).unwrap();
    assert!(run(&missing, "star", &dir.join("missing"), &[], |_| {}).unwrap_err().to_string().contains("missing.h5"));
    let lorene = text.replace("kind = \"tov\"\nrho_c = 1.28e-3", "kind = \"lorene\"\nfile = \"x.values\"");
    assert!(crate::run::runfile::parse(&lorene).unwrap_err().contains("is kind = \"from_data\""));
    let full = dir.join("full");
    run(&rf, "star", &full, &[], |_| {}).unwrap();
    let o = RunOutput::read(&full.join("star.h5")).unwrap();
    let f = o.series("fluid").unwrap();
    let rho: Vec<f64> = f.rows.iter().map(|r| r[1]).collect();
    println!("table star, one level, Cowling: rho_c(t) = {rho:?}");
    assert!(f.rows.iter().flatten().all(|v| v.is_finite()));
    assert!(rho.iter().all(|r| (r / rho[0] - 1.0).abs() < 0.02), "{rho:?}");
    let _ = std::fs::remove_dir_all(&dir);
}

/// Neutrino leakage through a run file (roadmap 0.10): `[neutrinos] scheme = "leakage"` with a synthetic table (the
/// leakage tests' composition) written in the stellarcollapse.org layout, a star heated by `pressure_factor` on two
/// levels: the keys are checked (scheme, sweeps, processes, the table required, the observer refused without
/// leakage), `check` describes the leakage, the `neutrinos` observer gives luminosities, and a run stopped with a
/// checkpoint and resumed (the optical depths in the checkpoint) is computationally equivalent to the run straight
/// through.
#[test]
fn leakage_from_a_run_file_stops_and_resumes_bit_for_bit() {
    use crate::hydro::eos::tabulated::{model::IdealModel, synthetic};
    let dir = std::env::temp_dir().join(format!("nr_leak_star_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let table = dir.join("synthetic_leak.h5");
    let mut t = synthetic(IdealModel { k: 100.0, gamma_c: 2.0, gamma_th: 1.75, a: 1e-3 }, [121, 41, 21], 1e-3);
    t.set_composition(crate::hydro::neutrinos::model_composition);
    t.write_stellarcollapse(&table, 0.0).unwrap();
    let text = format!(
        r#"
format = 4
defaults = "0.16"
system = "fluid"
[grid]
spacing = 1.0
points = 25
levels = 2
[initial_data]
kind = "tov"
rho_c = 1.28e-3
pressure_factor = 1.1
[fluid.eos]
kind = "tabulated"
table = "{}"
cold_temperature_mev = 0.001
atm_temperature_mev = 0.001
[fluid.atmosphere]
rho_atm = 1e-10
[neutrinos]
scheme = "leakage"
sweeps = 1
[evolution]
t_end = 1.2
cowling = true
[[observe]]
kind = "fluid"
every = 0.4
[[observe]]
kind = "neutrinos"
every = 0.4
"#,
        table.display()
    );
    let rf = crate::run::runfile::parse(&text).unwrap();
    // (`[neutrinos]` is a built-in table of the registry: kept in `sections`, read by `neutrinos::piece`)
    assert_eq!(crate::hydro::neutrinos::piece::of(&rf).unwrap(), Some(crate::hydro::neutrinos::piece::NeutrinoSpec::Leakage(crate::hydro::neutrinos::Leakage::default())));
    let d = describe(&rf);
    println!("{d}");
    assert!(d.contains("neutrinos: leakage") && d.contains("processes: beta, pair, plasmon, bremsstrahlung"), "{d}");
    for (bad, want) in [
        (text.replace("scheme = \"leakage\"", "scheme = \"m1\""), "sweeps belongs to scheme = \"leakage\" only"),
        (text.replace("scheme = \"leakage\"", "scheme = \"magic\""), "use \"leakage\" or \"m1\""),
        (text.replace("sweeps = 1", "closure = \"minerbo\""), "closure belongs to scheme = \"m1\" only"),
        (text.replace("sweeps = 1", "sweeps = 0"), "sweeps = 0: use a whole number ≥ 1"),
        (text.replace("sweeps = 1", "processes = [\"urca\"]"), "processes: 'urca' is not known"),
        (text.replace("sweeps = 1", "foo = 1"), "unknown key 'foo'"),
        (text.replace("[neutrinos]\nscheme = \"leakage\"\nsweeps = 1\n", ""), "neutrinos: needs [neutrinos]"),
        (text.replace("kind = \"neutrinos\"", "kind = \"neutrinos\"\nradii = [6.0]"), "radii has no effect with [neutrinos] scheme = \"leakage\""),
        (text.replace("kind = \"neutrinos\"", "kind = \"neutrinos\"\nn_theta = 8"), "n_theta has no effect"),
    ] {
        let e = crate::run::runfile::parse(&bad).unwrap_err();
        assert!(e.contains(want), "{e}");
    }
    let no_table = text
        .replace(&format!("kind = \"tabulated\"\ntable = \"{}\"\ncold_temperature_mev = 0.001\natm_temperature_mev = 0.001\n", table.display()), "kind = \"gamma_law\"\ngamma = 2.0\n")
        .replace("rho_c = 1.28e-3\n", "rho_c = 1.28e-3\nk = 100.0\n");
    assert!(crate::run::runfile::parse(&no_table).unwrap_err().contains("needs a tabulated equation of state"));
    let only_beta = crate::run::runfile::parse(&text.replace("sweeps = 1", "processes = [\"beta\"]")).unwrap();
    let n = *crate::hydro::neutrinos::piece::of(&only_beta).unwrap().unwrap().rates();
    assert!(n.beta && !n.pair && !n.plasmon && !n.bremsstrahlung);
    let (a, b) = (dir.join("straight"), dir.join("resumed"));
    run(&rf, "star", &a, &[], |_| {}).unwrap();
    run_with(&rf, "star", &b, &[], &RunOptions::default().checkpoint_minutes(1e9).stop_after_steps(Some(2)), |_| {}).unwrap();
    // the optical depths are a named section of the checkpoint
    let ck = crate::run::checkpoint::read(&b.join("checkpoints/star.ckpt"), &|_| true).unwrap();
    assert!(ck.section("leakage.tau").is_some_and(|s| s.as_f64().is_some_and(|v| !v.is_empty())));
    run(&rf, "star", &b, &[], |_| {}).unwrap();
    let (oa, ob) = (RunOutput::read(&a.join("star.h5")).unwrap(), RunOutput::read(&b.join("star.h5")).unwrap());
    for name in ["fluid", "neutrinos"] {
        let (sa, sb) = (oa.series(name).unwrap(), ob.series(name).unwrap());
        assert_eq!(sa.rows.len(), sb.rows.len());
        for (ra, rb) in sa.rows.iter().zip(&sb.rows) {
            assert!(ra.iter().zip(rb).all(|(x, y)| x.to_bits() == y.to_bits()), "{name}: {ra:?} vs {rb:?}");
        }
    }
    let nu = oa.series("neutrinos").unwrap();
    assert_eq!(nu.columns, ["t", "L_nue", "L_anue", "L_nux", "N_nue", "N_anue", "N_nux", "E_nue", "E_anue", "E_nux"]);
    for r in &nu.rows {
        println!("t = {:.2}: L = {:.3e} {:.3e} {:.3e} erg/s, mean energies {:.2} {:.2} {:.2} MeV", r[0], r[1], r[2], r[3], r[7], r[8], r[9]);
        assert!(r.iter().all(|v| v.is_finite()) && r[1] > 0.0 && r[3] > 0.0);
    }
    assert!(oa.attr("neutrinos").is_some_and(|s| s.contains("initial optical depths")));
    // depths that the sweeps at the start left unconverged: said
    let said = |keys: &str| {
        let short = crate::run::runfile::parse(&text.replace("sweeps = 1", &format!("sweeps = 1\n{keys}")).replace("t_end = 1.2", "t_end = 0.1")).unwrap();
        run(&short, "short", &a, &[], |_| {}).unwrap();
        RunOutput::read(&a.join("short.h5")).unwrap().attr("neutrinos").unwrap().to_string()
    };
    let (open, done) = (said("initial_sweeps = 2"), said("initial_tolerance = 0.01"));
    println!("{open}\n{done}");
    assert!(open.contains("after 2 sweeps") && open.contains("warning: not converged"), "{open}");
    assert!(!done.contains("warning"), "{done}");
    let _ = std::fs::remove_dir_all(&dir);
}

/// The M1 transport through a run file (roadmap 0.10): `[neutrinos] scheme = "m1"` with the synthetic table, a star
/// heated by `pressure_factor` on two levels: the keys are checked (closure, initial, tolerance, the leakage's keys
/// refused), `check` describes M1, the `neutrinos` observer gives luminosities through two spheres, the `fields`
/// observer writes nu_E and nu_flux_factor, and a run stopped with a checkpoint and resumed (the radiation, χ and the
/// boundary's budget in the checkpoint) is computationally equivalent to the run straight through.
#[test]
fn m1_from_a_run_file_stops_and_resumes_bit_for_bit() {
    use crate::hydro::eos::tabulated::{model::IdealModel, synthetic};
    let dir = std::env::temp_dir().join(format!("nr_m1_star_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let table = dir.join("synthetic_m1.h5");
    let mut t = synthetic(IdealModel { k: 100.0, gamma_c: 2.0, gamma_th: 1.75, a: 1e-3 }, [121, 41, 21], 1e-3);
    t.set_composition(crate::hydro::neutrinos::model_composition);
    t.write_stellarcollapse(&table, 0.0).unwrap();
    let text = format!(
        r#"
format = 4
defaults = "0.16"
system = "fluid"
[grid]
spacing = 1.0
points = 25
levels = 2
[initial_data]
kind = "tov"
rho_c = 1.28e-3
pressure_factor = 1.1
[fluid.eos]
kind = "tabulated"
table = "{}"
cold_temperature_mev = 0.001
atm_temperature_mev = 0.001
[fluid.atmosphere]
rho_atm = 1e-10
[neutrinos]
scheme = "m1"
initial = "equilibrium"
[evolution]
t_end = 1.2
cowling = true
[[observe]]
kind = "fluid"
every = 0.4
[[observe]]
kind = "neutrinos"
every = 0.4
radii = [6.0, 9.0]
[[observe]]
kind = "fields"
every = 1.2
fields = ["rho", "nu_E", "nu_flux_factor"]
levels = [2]
"#,
        table.display()
    );
    let rf = crate::run::runfile::parse(&text).unwrap();
    assert_eq!(crate::hydro::neutrinos::piece::of(&rf).unwrap(), Some(crate::hydro::neutrinos::piece::NeutrinoSpec::M1(crate::hydro::m1::M1 { initial: crate::hydro::m1::Initial::Equilibrium, ..Default::default() })));
    let d = describe(&rf);
    println!("{d}");
    assert!(d.contains("neutrinos: M1 transport") && d.contains("Minerbo closure"), "{d}");
    for (bad, want) in [
        (text.replace("initial = \"equilibrium\"", "sweeps = 2"), "sweeps belongs to scheme = \"leakage\" only"),
        (text.replace("initial = \"equilibrium\"", "initial = \"hot\""), "\"zero\" or \"equilibrium\""),
        (text.replace("initial = \"equilibrium\"", "closure = \"levermore\""), "\"minerbo\" or \"eddington\""),
        (text.replace("initial = \"equilibrium\"", "tolerance = 0.5"), "tolerance = 0.5: use a number > 0 and < 0.01"),
        (text.replace("initial = \"equilibrium\"", "opacity_correction = 1"), "true or false"),
        (text.replace("initial = \"equilibrium\"", "opacity_correction = false\ncorrection_max = 10.0"), "correction_max has no effect"),
        (text.replace("radii = [6.0, 9.0]", "radii = [6.0, 12.5]"), "the sphere of radius 12.5 does not lie inside"),
    ] {
        let e = crate::run::runfile::parse(&bad).unwrap_err();
        assert!(e.contains(want), "{e}");
    }
    let edd = crate::run::runfile::parse(&text.replace("initial = \"equilibrium\"", "closure = \"eddington\"\nopacity_correction = false")).unwrap();
    assert!(matches!(crate::hydro::neutrinos::piece::of(&edd).unwrap(), Some(crate::hydro::neutrinos::piece::NeutrinoSpec::M1(m)) if m.closure == crate::hydro::m1::ClosureKind::Eddington && !m.opacity_correction));
    let (a, b) = (dir.join("straight"), dir.join("resumed"));
    run(&rf, "star", &a, &[], |_| {}).unwrap();
    run_with(&rf, "star", &b, &[], &RunOptions::default().checkpoint_minutes(1e9).stop_after_steps(Some(2)), |_| {}).unwrap();
    // the radiation is in named sections of the checkpoint
    let ck = crate::run::checkpoint::read(&b.join("checkpoints/star.ckpt"), &|_| true).unwrap();
    for s in ["m1.rad", "m1.chi", "m1.boundary", "m1.counters"] {
        assert!(ck.section(s).is_some_and(|s| s.as_f64().is_some_and(|v| !v.is_empty())), "{s}");
    }
    run(&rf, "star", &b, &[], |_| {}).unwrap();
    let (oa, ob) = (RunOutput::read(&a.join("star.h5")).unwrap(), RunOutput::read(&b.join("star.h5")).unwrap());
    for name in ["fluid", "neutrinos"] {
        let (sa, sb) = (oa.series(name).unwrap(), ob.series(name).unwrap());
        assert_eq!(sa.rows.len(), sb.rows.len());
        for (ra, rb) in sa.rows.iter().zip(&sb.rows) {
            assert!(ra.iter().zip(rb).all(|(x, y)| x.to_bits() == y.to_bits()), "{name}: {ra:?} vs {rb:?}");
        }
    }
    let nu = oa.series("neutrinos").unwrap();
    assert_eq!(nu.columns.len(), 21);
    assert_eq!(&nu.columns[19..], ["m1_fallbacks", "m1_failures"]);
    assert_eq!(nu.columns[1], "r6_L_nue");
    for r in &nu.rows {
        println!("t = {:.2}: through r = 6: L = {:.3e} {:.3e} {:.3e} erg/s, mean energies {:.2} {:.2} {:.2} MeV; r = 9: L = {:.3e} {:.3e} {:.3e}", r[0], r[1], r[2], r[3], r[7], r[8], r[9], r[10], r[11], r[12]);
        assert!(r.iter().all(|v| v.is_finite()));
    }
    assert!(nu.rows.last().unwrap()[1] > 0.0);
    // the 3D output holds the radiation
    let h5: Vec<_> = std::fs::read_dir(a.join("star_fields")).unwrap().filter_map(|e| e.ok()).map(|e| e.path()).filter(|p| p.extension().is_some_and(|x| x == "h5")).collect();
    assert!(!h5.is_empty());
    let bytes = std::fs::read(&h5[0]).unwrap();
    assert!(bytes.windows(4).any(|w| w == b"nu_E"));
    // without M1 the radiation's fields are refused
    let mut no_m1 = rf.clone();
    no_m1.sections.remove("neutrinos");
    no_m1.observe.retain(|o| o.kind != "neutrinos");
    assert!(run(&no_m1, "star", &dir.join("no"), &[], |_| {}).unwrap_err().contains("needs the M1 transport"));
    let _ = std::fs::remove_dir_all(&dir);
}



/// A refined star (two levels, coupled to Z4c, the finer box following it): the run file of test 5.
const REFINED_STAR: &str = r#"
format = 4
defaults = "0.16"
system = "fluid"
[grid]
spacing = 1.0
points = 25
levels = 2
[grid.follow]
body = 1
[initial_data]
kind = "tov"
rho_c = 1.28e-3
k = 100.0
[fluid.eos]
kind = "gamma_law"
gamma = 2.0
[fluid.atmosphere]
rho_atm = 1e-10
[gauge]
eta = 2.0
[evolution]
t_end = 1.5
[evolution.damping]
kappa1 = 0.02
[[observe]]
kind = "fluid"
every = 0.25
[[observe]]
kind = "constraints"
every = 0.5
r_out = 4.0
"#;

fn same_series(a: &RunOutput, b: &RunOutput, names: &[&str]) {
    for name in names {
        let (sa, sb) = (a.series(name).unwrap(), b.series(name).unwrap());
        assert_eq!(sa.rows.len(), sb.rows.len(), "{name}");
        for (ra, rb) in sa.rows.iter().zip(&sb.rows) {
            assert!(ra.iter().zip(rb).all(|(x, y)| x.to_bits() == y.to_bits()), "{name}: {ra:?} vs {rb:?}");
        }
    }
}

/// Roadmap 0.10: a refined run with the magnetic field turned on and B = 0 (`[fluid.magnetic]` without an
/// amplitude) gives output computationally equivalent to the hydrodynamic run's (the field's code paths reduce to the
/// hydrodynamic operations: the run of test 5, coupled to Z4c, its box following the star).
#[test]
fn a_zero_magnetic_field_reproduces_the_refined_run_bit_for_bit() {
    let base = std::env::temp_dir().join(format!("nr_mhd_zero_{}", std::process::id()));
    // (the hydrodynamic run with the magnetised run's treatment of a failed recovery, "atmosphere": the default
    // without the field is keep_density since 0.10)
    let hydro = crate::run::runfile::parse(&REFINED_STAR.replace("rho_atm = 1e-10", "rho_atm = 1e-10\nfailed_recovery = \"atmosphere\"")).unwrap();
    let mhd = crate::run::runfile::parse(&format!("{REFINED_STAR}[fluid.magnetic]\n[[observe]]\nkind = \"magnetic\"\nevery = 0.5\n")).unwrap();
    assert!(describe(&mhd).contains("magnetic field (ideal GRMHD"), "{}", describe(&mhd));
    run(&hydro, "star", &base.join("hydro"), &[], |_| {}).unwrap();
    run(&mhd, "star", &base.join("mhd"), &[], |_| {}).unwrap();
    let (oa, ob) = (RunOutput::read(&base.join("hydro/star.h5")).unwrap(), RunOutput::read(&base.join("mhd/star.h5")).unwrap());
    same_series(&oa, &ob, &["fluid", "constraints"]);
    let m = ob.series("magnetic").unwrap();
    assert_eq!(m.columns, ["t", "E_mag", "divB_max", "divB_L2", "B_max"]);
    assert!(m.rows.iter().all(|r| r[1] == 0.0 && r[2] == 0.0 && r[4] == 0.0));
    std::fs::remove_dir_all(&base).ok();
}

/// Roadmap 0.10: a magnetised star from a run file (the poloidal field of IllinoisGRMHD's tests, n_s = 1, P_cut 4%,
/// max |B| = 10⁻⁴ ≈ 8 × 10¹⁵ G, on the refined star of test 5): the `magnetic` observer's ∇·B stays at round-off
/// against |B|/h, the magnetic energy changes little in this short run, and a run stopped with a checkpoint and
/// resumed is computationally equivalent to the run straight through (the magnetic state is in the checkpoint).
#[test]
fn a_magnetised_star_from_a_run_file() {
    let text = format!("{REFINED_STAR}[fluid.magnetic]\nb_max = 1e-4\nn_s = 1\np_cut = 0.04\n[[observe]]\nkind = \"magnetic\"\nevery = 0.25\n");
    let rf = crate::run::runfile::parse(&text).unwrap();
    println!("{}", describe(&rf));
    let base = std::env::temp_dir().join(format!("nr_mhd_star_{}", std::process::id()));
    let (a, b) = (base.join("straight"), base.join("resumed"));
    run(&rf, "star", &a, &[], |_| {}).unwrap();
    run_with(&rf, "star", &b, &[], &RunOptions { checkpoint_minutes: Some(1e9), stop_after_steps: Some(3), ..Default::default() }, |_| {}).unwrap();
    run(&rf, "star", &b, &[], |_| {}).unwrap();
    let (oa, ob) = (RunOutput::read(&a.join("star.h5")).unwrap(), RunOutput::read(&b.join("star.h5")).unwrap());
    same_series(&oa, &ob, &["fluid", "constraints", "magnetic"]);
    let m = &oa.series("magnetic").unwrap().rows;
    for r in m {
        println!("t = {}: E_mag {:.6e}, max|div B| {:.2e}, L2 {:.2e}, max|B| {:.4e}", r[0], r[1], r[2], r[3], r[4]);
    }
    let (first, last) = (&m[0], m.last().unwrap());
    assert!((first[4] / 1e-4 - 1.0).abs() < 1e-12, "{}", first[4]);
    // the finest spacing is 0.5: |B̃|/h ≈ 2 × 10⁻⁴
    assert!(m.iter().all(|r| r[2] < 1e-15), "div B");
    assert!((last[1] / first[1] - 1.0).abs() < 0.05, "E_mag {} → {}", first[1], last[1]);
    std::fs::remove_dir_all(&base).ok();
}

/// Roadmap 0.10: `[fluid] e_mag` sets the field's amplitude from a target magnetic energy (here Wen et al. 2026's
/// 2.5 × 10⁴⁹ erg = 1.399 × 10⁻⁵ M_sun c², on the refined star of test 5): the `magnetic` observer's first E_mag is
/// the target to round-off. The `fields` observer writes B^i, b² and ∇·B̃ (the cells' values averaged to the
/// points): ∇·B̃ at round-off against |B|/h, b² ≥ δ_ij B^i B^j for the star at rest, B finite; asking for them without the
/// field is refused, as are two amplitude keys.
#[test]
fn a_magnetic_energy_from_a_run_file_and_the_field_in_3d_output() {
    let e_target = 2.5e49 / crate::hydro::mhd::ENERGY_UNIT_ERG;
    assert!((e_target / 1.399e-5 - 1.0).abs() < 1e-3, "{e_target:e}");
    let fields = "[[observe]]\nkind = \"fields\"\nevery = 0.5\nfields = [\"rho\", \"B\", \"b2\", \"divB\"]\nlevels = [2]\n";
    let text =
        format!("{}[fluid.magnetic]\ne_mag = {e_target:e}\nn_s = 1\np_cut = 0.04\n[[observe]]\nkind = \"magnetic\"\nevery = 0.25\n{fields}", REFINED_STAR.replace("t_end = 1.5", "t_end = 0.5"));
    let rf = crate::run::runfile::parse(&text).unwrap();
    let base = std::env::temp_dir().join(format!("nr_mhd_emag_{}", std::process::id()));
    run(&rf, "star", &base, &[], |_| {}).unwrap();
    let o = RunOutput::read(&base.join("star.h5")).unwrap();
    let m = &o.series("magnetic").unwrap().rows;
    println!("e_mag = {e_target:.6e}: E_mag(0) = {:.6e}, max |B| {:.3e} ({:.2e} G)", m[0][1], m[0][4], m[0][4] * crate::hydro::mhd::B_UNIT_GAUSS);
    assert!((m[0][1] / e_target - 1.0).abs() < 1e-12, "{}", m[0][1]);
    // the fields output of t = 0 on level 2
    let f = hdf5_pure::File::open(base.join("star_fields/000000.h5")).unwrap();
    let read = |name: &str| f.dataset(&format!("level2_box1/{name}")).unwrap().read_f64().unwrap();
    let (rho, b, b2, div) = (read("rho"), read("B"), read("b2"), read("divB"));
    assert_eq!(b.len(), 3 * rho.len());
    let bmax = b.chunks(3).fold(0.0f64, |s, v| s.max((v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt()));
    let dmax = div.iter().fold(0.0f64, |s, v| s.max(v.abs()));
    // at rest b² = B_i B^i (the conformal factor at the star: B_i B^i = ψ⁴ δ_ij B^i B^j, so compare within it)
    let ratio = b
        .chunks(3)
        .zip(&b2)
        .filter(|(v, _)| v.iter().any(|x| *x != 0.0))
        .map(|(v, w)| w / (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]))
        .fold((f64::INFINITY, 0.0f64), |(lo, hi), r| (lo.min(r), hi.max(r)));
    println!("fields output, level 2: max |B| {bmax:.3e}, max |div B~| {dmax:.1e} (|B|/h = {:.1e}), b^2 / (delta_ij B^i B^j) in [{:.3}, {:.3}]", bmax / 0.5, ratio.0, ratio.1);
    assert!(b.iter().chain(&b2).chain(&div).all(|v| v.is_finite()));
    assert!(bmax > 0.0 && dmax < 1e-12 * bmax / 0.5);
    // (≥ 1: ψ⁴ ≥ 1, and the mean of B² over a point's eight cells is at least the square of their mean B)
    assert!(ratio.0 >= 1.0 - 1e-12, "{ratio:?}");
    // refused: the magnetic fields without the field, and two amplitudes
    let plain = format!("{REFINED_STAR}{fields}");
    assert!(crate::run::runfile::parse(&plain).and_then(|r| crate::run::runner::validate(&r)).unwrap_err().contains("needs the magnetic field"));
    assert!(crate::run::runfile::parse(&text.replace("n_s = 1", "n_s = 1\nb_max = 1e-4")).unwrap_err().contains("one of a_b, b_max and e_mag"));
    std::fs::remove_dir_all(&base).ok();
}

/// M1's counters (fallbacks and failed implicit solves) and the boundary's budget are the checkpoint sections
/// `m1.counters` and `m1.boundary` of `[neutrinos]` (before the port, the failures survived a resume only through an
/// output attribute): saved from one tree, restored into a fresh one (as a resumed run does), they are equal; the
/// output's attributes `m1_fallbacks` and `m1_failures` are written at the end of a run and on failure.
#[test]
fn m1_counters_are_a_checkpoint_section() {
    use crate::hydro::neutrinos::tests::{flat_tree, leak_eos, pressure};
    use crate::run::registry::Physics;
    let p = pressure(1e-4, 5.0);
    let make = || {
        let mut f = FluidTree::new(flat_tree(&[vec![(9, 0.1, [0.0; 3])]]), FluidOptions::new(leak_eos(), 1e-10), move |_| [1e-4, 0.0, 0.0, 0.0, p], crate::spacetime::z4c::Z4cParams::default(), 0.1, true).unwrap();
        f.set_ye_with(|_, rho, lt| crate::hydro::neutrinos::model_beta_ye(rho, lt.exp())).unwrap();
        f.enable_mhd(crate::hydro::mhd::MhdParams::new(30.0), |x: [f64; 3], _| [-0.01 * x[1], 0.01 * x[0], 0.0]).unwrap();
        f.enable_m1(crate::hydro::m1::M1::default()).unwrap();
        f
    };
    let phys = crate::hydro::neutrinos::piece::Neutrinos { spec: crate::hydro::neutrinos::piece::NeutrinoSpec::M1(crate::hydro::m1::M1::default()) };
    let mut a = make();
    (a.m1_fallbacks, a.m1_failures) = (11, 7);
    a.m1_left = [1.0, 2.0, 3.0, 4.0, 5.0];
    let ck = crate::run::checkpoint::Checkpoint { header: toml::Table::new(), sections: phys.save_fluid(&a) };
    let mut b = make();
    phys.restore_fluid(&mut b, &ck).unwrap();
    assert_eq!((b.m1_fallbacks, b.m1_failures, b.m1_left), (11, 7, [1.0, 2.0, 3.0, 4.0, 5.0]));
    let mut out = RunOutput::new();
    phys.note_fluid(&b, &mut out);
    assert_eq!((out.attr("m1_fallbacks"), out.attr("m1_failures")), (Some("11"), Some("7")));
}