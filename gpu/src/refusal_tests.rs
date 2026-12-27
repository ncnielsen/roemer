//! What a run or a program asks for is computed as the processor computes it, or refused by name: the periodic boundary
//! on one grid, and matter models recognised by what they are, not by how many fields they have.

use crate::{gpu_available, GpuRefinedTree, GpuZ4c, Storage};
use numerical_relativity::mesh::refinement_tree::RefinedTree;
use numerical_relativity::spacetime::matter::{Matter, MatterDerivs, MatterPoint, Maxwell, ScalarField, StressEnergy};
use numerical_relativity::spacetime::z4c::Z4cParams;
use numerical_relativity::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
use std::sync::Arc;

/// Six fields, as Maxwell has, but other equations: every field decays.
struct SixDecayingFields;

impl Matter for SixDecayingFields {
    fn name(&self) -> &str {
        "six-decaying-fields"
    }
    fn field_names(&self) -> &[&'static str] {
        &["a", "b", "c", "d", "e", "f"]
    }
    fn stress_energy(&self, _p: &MatterPoint) -> StressEnergy {
        StressEnergy { rho: 0.0, s_i: [0.0; 3], s_ij: [0.0; 6], s: 0.0 }
    }
    fn rhs(&self, p: &MatterPoint, _d: &MatterDerivs, out: &mut [f64]) {
        for (o, f) in out.iter_mut().zip(p.fields) {
            *o = -f;
        }
    }
}

fn pulse(x: [f64; 3]) -> ([f64; 6], [f64; 6], f64, [f64; 3]) {
    let g = 0.01 * (-(x[0] * x[0] + x[1] * x[1] + 0.5 * x[2] * x[2]) / 1.5).exp();
    ([1.0 + g, 0.3 * g, 0.0, 1.0 - 0.5 * g, 0.0, 1.0 + 0.2 * g], [0.1 * g, 0.0, 0.0, 0.0, 0.2 * g, 0.0], 1.0 - g, [0.0, 0.3 * g, 0.0])
}

fn differing(a: &Z4cGrid, b: &Z4cGrid) -> usize {
    assert_eq!(a.raw().len(), b.raw().len());
    a.raw().iter().zip(b.raw()).filter(|(x, y)| x.to_bits() != y.to_bits()).count()
}

/// A run file on the processor, on the GPU, and stopped and resumed on the GPU: every series and every 3D output of
/// the same bits.
pub(crate) fn run_file_on_both(tag: &str, text: &str, series: &[&str]) {
    use numerical_relativity::run::output::RunOutput;
    use numerical_relativity::run::runner::{run_with, RunOptions};
    let base = std::env::temp_dir().join(format!("nr_gpu_{tag}_{}", std::process::id()));
    let cpu_rf = numerical_relativity::run::runfile::parse(text).unwrap();
    let gpu_rf = numerical_relativity::run::runfile::parse(&format!("{text}[device]\nkind = \"gpu\"\n")).unwrap();
    let opts = crate::gpu_options();
    let (dc, dg, dr) = (base.join("cpu"), base.join("gpu"), base.join("resumed"));
    run_with(&cpu_rf, "r", &dc, &[], &RunOptions::default(), |_| {}).unwrap();
    run_with(&gpu_rf, "r", &dg, &[], &opts, |_| {}).unwrap();
    run_with(&gpu_rf, "r", &dr, &[], &opts.clone().stop_after_steps(Some(3)), |_| {}).unwrap();
    run_with(&gpu_rf, "r", &dr, &[], &opts, |_| {}).unwrap();
    let read = |d: &std::path::Path| RunOutput::read(&d.join("r.h5")).unwrap();
    let (c, g, r) = (read(&dc), read(&dg), read(&dr));
    let bits = |o: &RunOutput, s: &str| o.series(s).unwrap().rows.iter().flatten().map(|v| v.to_bits()).collect::<Vec<_>>();
    for s in series {
        assert!(c.series(s).unwrap().rows.iter().flatten().all(|v| v.is_finite()), "{tag} {s}: the processor's values");
        assert_eq!(bits(&c, s), bits(&g, s), "{tag} {s}: the GPU run differs from the processor's");
        assert_eq!(bits(&c, s), bits(&r, s), "{tag} {s}: the resumed GPU run differs");
    }
    let _ = std::fs::remove_dir_all(&base);
}

/// `[boundary] kind = "periodic"` of a vacuum run (a moving black hole on one grid, about a centre of its own) on the GPU:
/// the processor's values.
#[test]
fn a_periodic_run_file_equals_the_processors() {
    if !gpu_available() {
        println!("periodic run file skipped: no GPU device");
        return;
    }
    let text = r#"
format = 4
defaults = "0.16"
system = "vacuum"
[grid]
spacing = 0.2
points = 17
centre = [1.0, -0.4, 0.2]
[boundary]
kind = "periodic"
[initial_data]
kind = "punctures"
[[initial_data.puncture]]
bare_mass = 0.5
position = [1.05, -0.35, 0.25]
momentum = [0.1, 0.0, 0.0]
[gauge]
initial = "pre_collapsed"
eta = 2.0
[evolution]
t_end = 0.4
[evolution.damping]
kappa1 = 0.02
[[observe]]
kind = "constraints"
every = 0.1
[[observe]]
kind = "track"
every = 0.1
"#;
    run_file_on_both("periodic_hole", text, &["constraints", "track"]);
}

/// The same with matter on the grid: a boson star's complex scalar field.
#[test]
fn a_periodic_boson_star_equals_the_processors() {
    if !gpu_available() {
        println!("periodic boson star skipped: no GPU device");
        return;
    }
    let text = r#"
format = 4
defaults = "0.16"
system = "complex_scalar"
[grid]
spacing = 0.8
points = 17
[boundary]
kind = "periodic"
[complex_scalar]
potential = "mini"
[initial_data]
kind = "boson_star"
dr = 0.002
[[initial_data.star]]
central_amplitude = 0.07
position = [0.2, 0.0, 0.0]
velocity = [0.1, 0.0, 0.0]
[gauge]
eta = 2.0
[evolution]
t_end = 1.0
[evolution.damping]
kappa1 = 0.02
[[observe]]
kind = "constraints"
every = 0.4
[[observe]]
kind = "noether"
every = 0.4
"#;
    run_file_on_both("periodic_boson", text, &["constraints", "noether"]);
}

/// A model with six fields that is not Maxwell is refused by its name wherever a processor grid goes to the GPU; it
/// was taken for Maxwell by its number of fields.
#[test]
fn six_fields_are_not_taken_for_maxwell() {
    use crate::evolvers::{GpuZ4cEvolver, RamExpansionZ4cEvolver};
    use numerical_relativity::run::simulation::Integrator;
    if !gpu_available() {
        println!("six fields skipped: no GPU device");
        return;
    }
    let grid = |m: Arc<dyn Matter>| {
        let mut g = Z4cGrid::new_with_matter(13, 0.4, Z4cBoundary::Sommerfeld, m);
        g.fill_from_adm(pulse);
        g
    };
    let tree = |m: Arc<dyn Matter>| RefinedTree::new(vec![vec![(grid(m), [0.0; 3])]]).unwrap();
    let p = Z4cParams::default();
    let refused = |what: &str, r: Result<(), String>| {
        let e = r.expect_err(what);
        assert!(e.contains("six-decaying-fields") && e.contains("GpuMatter"), "{what}: {e}");
        println!("{what}: {e}");
    };
    let six = || -> Arc<dyn Matter> { Arc::new(SixDecayingFields) };
    refused("GpuZ4c::for_grid", GpuZ4c::for_grid(&grid(six()), Storage::Rk4).map(|_| ()).map_err(Into::into));
    refused("GpuRefinedTree::new", GpuRefinedTree::new(&tree(six())).map(|_| ()).map_err(Into::into));
    refused("GpuRefined::new", crate::GpuRefined::new(&numerical_relativity::mesh::refinement::Refined::new(vec![grid(six())])).map(|_| ()).map_err(Into::into));
    let periodic = Z4cGrid::new_with_matter(13, 0.4, Z4cBoundary::Periodic, six());
    refused("GpuPeriodic::of_grid", crate::cosmology::GpuPeriodic::of_grid(&periodic, p, 0.1).map(|_| ()));
    refused("GpuZ4cEvolver::new", GpuZ4cEvolver::new(grid(six()), p, Integrator::Rk4, 0.1, None).map(|_| ()).map_err(|e| e.to_string()));
    refused("RamExpansionZ4cEvolver::new", RamExpansionZ4cEvolver::new(grid(six()), p, 0.1, 6, None).map(|_| ()).map_err(|e| e.to_string()));
    // Maxwell itself still is
    GpuZ4c::for_grid(&grid(Arc::new(Maxwell)), Storage::Rk4).unwrap();
    GpuRefinedTree::new(&tree(Arc::new(Maxwell))).unwrap();
    RamExpansionZ4cEvolver::new(grid(Arc::new(Maxwell)), p, 0.1, 6, None).map(|_| ()).unwrap();
}

/// A model of the user's on a refinement tree, given with its `GpuMatter`: the processor tree's values after every step;
/// without it, or with another model's, the tree is refused by name.
#[test]
fn a_users_matter_on_a_tree_equals_the_processors() {
    if !gpu_available() {
        println!("user matter on a tree skipped: no GPU device");
        return;
    }
    let params = Z4cParams::default();
    let make = || {
        let boxes = [(17, 0.4), (17, 0.2)].map(|(n, h)| vec![(Z4cGrid::new_with_matter(n, h, Z4cBoundary::Sommerfeld, Arc::new(ScalarField)), [0.0; 3])]);
        let mut t = RefinedTree::new(boxes.into()).unwrap();
        t.levels[0][0].grid.set_radpower(Some(1.0));
        t.fill_from_adm(pulse);
        for node in t.levels.iter_mut().flatten() {
            let st = node.grid.raw().len() / node.grid.n().pow(3);
            let n = node.grid.n();
            let pts: Vec<[f64; 3]> = (0..n * n * n).map(|p| node.grid.point(p / (n * n), (p / n) % n, p % n)).collect();
            for (row, x) in node.grid.raw_mut().chunks_mut(st).zip(pts) {
                row[st - 2] = 0.05 * (-(x[0] * x[0] + x[1] * x[1] + x[2] * x[2])).exp();
            }
        }
        t
    };
    let (mut cpu, mut mirror) = (make(), make());
    let mut gpu = GpuRefinedTree::with_matter(&mirror, &ScalarField).unwrap();
    for step in 0..3 {
        cpu.step(0.1, &params, 0.1);
        gpu.step(0.1, &params, 0.1).unwrap();
        gpu.download_into(&mut mirror).unwrap();
        for (a, b) in cpu.levels.iter().flatten().zip(mirror.levels.iter().flatten()) {
            assert_eq!(differing(&a.grid, &b.grid), 0, "step {step}");
        }
    }
    let name = ScalarField.name();
    let e = GpuRefinedTree::new(&mirror).map(|_| ()).expect_err("no GpuMatter");
    assert!(e.contains(name) && e.contains("GpuMatter"), "{e}");
    let e = GpuRefinedTree::with_matter(&mirror, &Maxwell).map(|_| ()).expect_err("another model's");
    assert!(e.contains(name) && e.contains(Maxwell.name()), "{e}");
}

/// Two chains of boxes with a user's scalar field that move and merge: the processor tree's values after every step, time
/// histories included. A tree of one box gives the values of one grid with the same model.
#[test]
fn a_users_matter_on_boxes_that_merge_equals_the_processors() {
    use numerical_relativity::mesh::refinement_tree::FollowTarget;
    if !gpu_available() {
        println!("user matter on moving boxes skipped: no GPU device");
        return;
    }
    let params = Z4cParams::default();
    let fill = |t: &mut RefinedTree| {
        t.levels[0][0].grid.set_radpower(Some(1.0));
        t.fill_from_adm(pulse);
        for node in t.levels.iter_mut().flatten() {
            let (n, st, o) = (node.grid.n(), node.grid.raw().len() / node.grid.n().pow(3), node.origin);
            let pts: Vec<[f64; 3]> = (0..n * n * n).map(|p| node.grid.point(p / (n * n), (p / n) % n, p % n)).collect();
            for (row, x) in node.grid.raw_mut().chunks_mut(st).zip(pts) {
                let x: [f64; 3] = std::array::from_fn(|a| x[a] + o[a]);
                row[st - 4] = 0.05 * (-(x[0] * x[0] + 0.7 * x[1] * x[1] + x[2] * x[2]) / 4.0).exp();
            }
        }
    };
    let chains = || {
        let mut layout = RefinedTree::puncture_layout_with(29, 17, 0.8, 3, 1, [0.0; 3], &[[-4.8, 0.0, 0.0], [4.8, 0.0, 0.0]], Some(Arc::new(ScalarField)));
        for (g, _) in layout[2].iter_mut() {
            *g = Z4cGrid::new_with_matter(9, 0.2, Z4cBoundary::Sommerfeld, Arc::new(ScalarField));
        }
        let mut t = RefinedTree::new(layout).unwrap();
        fill(&mut t);
        t
    };
    let (mut cpu, mut mirror) = (chains(), chains());
    let mut gpu = GpuRefinedTree::with_matter(&mirror, &ScalarField).unwrap();
    let boxes = |t: &RefinedTree| t.levels.iter().map(|l| l.len()).sum::<usize>();
    let start = boxes(&cpu);
    let (mut x, mut moves) = (4.8, 0);
    for step in 0..12 {
        cpu.step(0.2, &params, 0.1);
        gpu.step(0.2, &params, 0.1).unwrap();
        x -= 0.2;
        let pts = [[-x, 0.0, 0.0], [x, 0.0, 0.0]];
        let target = FollowTarget::Punctures(&pts);
        if cpu.needs_follow_to(1, target) {
            cpu.follow(1, &pts).unwrap();
            gpu.follow(&mut mirror, 1, target).unwrap();
            moves += 1;
        }
        gpu.download_into(&mut mirror).unwrap();
        assert_eq!(boxes(&cpu), boxes(&mirror));
        for l in 0..cpu.levels.len() {
            for (i, (a, b)) in cpu.levels[l].iter().zip(&mirror.levels[l]).enumerate() {
                assert_eq!(differing(&a.grid, &b.grid), 0, "step {step}, level {l} box {i}");
                let bits = |o: Option<&[f64]>| o.map(|v| v.iter().map(|x| x.to_bits()).collect::<Vec<_>>());
                assert!(bits(cpu.older(l, i)) == bits(mirror.older(l, i)), "step {step}, level {l} box {i}: time history");
            }
        }
    }
    assert!(moves >= 3 && boxes(&cpu) < start, "{moves} moves, {} of {start} boxes", boxes(&cpu));

    let mut one = RefinedTree::new(vec![vec![(Z4cGrid::new_with_matter(17, 0.4, Z4cBoundary::Sommerfeld, Arc::new(ScalarField)), [0.0; 3])]]).unwrap();
    fill(&mut one);
    let g = &one.levels[0][0].grid;
    let mut grid = GpuZ4c::with_matter(g.n(), g.h(), g.raw(), Storage::Rk4, &ScalarField).unwrap();
    grid.set_radpower(g.radpower()).unwrap();
    let mut tree = GpuRefinedTree::with_matter(&one, &ScalarField).unwrap();
    let mut out = g.clone();
    for step in 0..5 {
        grid.step_rk4(0.1, &params, 0.1).unwrap();
        tree.step(0.1, &params, 0.1).unwrap();
        grid.download_state(out.raw_mut()).unwrap();
        tree.download_into(&mut one).unwrap();
        assert_eq!(differing(&out, &one.levels[0][0].grid), 0, "one box, step {step}");
    }
}

/// The right model with other parameters, and a tree whose boxes have different models, are refused by name.
#[test]
fn other_parameters_and_mixed_trees_are_refused() {
    use numerical_relativity::spacetime::matter::MaxwellCleaning;
    if !gpu_available() {
        println!("other parameters skipped: no GPU device");
        return;
    }
    let grid = |n, h, m: Arc<dyn Matter>| Z4cGrid::new_with_matter(n, h, Z4cBoundary::Sommerfeld, m);
    let clean = |kappa| MaxwellCleaning::new(kappa);
    let g = grid(17, 0.4, Arc::new(clean(1.0)));
    GpuZ4c::for_grid_with(&g, Storage::Rk4, Some(&clean(1.0))).unwrap();
    let e = GpuZ4c::for_grid_with(&g, Storage::Rk4, Some(&clean(0.5))).map(|_| ()).expect_err("another κ");
    assert!(e.contains("maxwell-cleaning") && e.contains("parameters"), "{e}");
    let tree = |a: Arc<dyn Matter>, b: Arc<dyn Matter>| RefinedTree::new(vec![vec![(grid(17, 0.4, a), [0.0; 3])], vec![(grid(17, 0.2, b), [0.0; 3])]]).unwrap();
    GpuRefinedTree::new(&tree(Arc::new(Maxwell), Arc::new(Maxwell))).unwrap();
    for (a, b) in [(Arc::new(Maxwell) as Arc<dyn Matter>, Arc::new(SixDecayingFields) as Arc<dyn Matter>), (Arc::new(clean(1.0)), Arc::new(clean(0.5)))] {
        let name = b.name().to_string();
        let e = GpuRefinedTree::new(&tree(a, b)).map(|_| ()).expect_err("boxes with different matter");
        assert!(e.contains(&name) && e.contains("level 1 box 0"), "{e}");
    }
}

/// The evolvers with the radiative boundary refuse a periodic grid, naming the key.
#[test]
fn radiative_evolvers_refuse_a_periodic_grid() {
    use crate::evolvers::{GpuZ4cEvolver, RamExpansionZ4cEvolver};
    use numerical_relativity::run::simulation::Integrator;
    if !gpu_available() {
        println!("periodic grid refused: skipped, no GPU device");
        return;
    }
    let grid = || Z4cGrid::new(13, 0.4, Z4cBoundary::Periodic);
    let p = Z4cParams::default();
    let refused = |what: &str, r: Result<(), String>| {
        let e = r.expect_err(what);
        assert!(e.contains("[boundary] kind = \"periodic\""), "{what}: {e}");
    };
    refused("GpuZ4c::for_grid", GpuZ4c::for_grid(&grid(), Storage::Rk4).map(|_| ()).map_err(Into::into));
    refused("GpuRefinedTree::new", GpuRefinedTree::new(&RefinedTree::new(vec![vec![(grid(), [0.0; 3])]]).unwrap()).map(|_| ()).map_err(Into::into));
    refused("GpuZ4cEvolver::new", GpuZ4cEvolver::new(grid(), p, Integrator::Rk4, 0.1, None).map(|_| ()).map_err(|e| e.to_string()));
    refused("RamExpansionZ4cEvolver::new", RamExpansionZ4cEvolver::new(grid(), p, 0.1, 6, None).map(|_| ()).map_err(|e| e.to_string()));
}

/// `roemer check` of a run on several cards: an extension's error keeps its kind (it arrived as a text, and counted as
/// the device's). Needs no card.
#[test]
fn a_check_of_several_cards_keeps_the_kind_of_an_error() {
    use numerical_relativity::run::registry::{InitialData, InitialDataEntry, Registry};
    use numerical_relativity::Error;
    use numerical_relativity::run::registry::{toml::Table, FillCx};
    use std::sync::atomic::{AtomicBool, Ordering::Relaxed};
    // (as a table on disk that is damaged after the file was read)
    static DAMAGED: AtomicBool = AtomicBool::new(false);
    struct Data;
    impl InitialData for Data {
        fn describe(&self) -> String {
            "data".into()
        }
        fn fill_tree(&self, _: &mut numerical_relativity::mesh::refinement_tree::RefinedTree, _: &FillCx) -> numerical_relativity::Result<()> {
            Ok(())
        }
    }
    fn broken(_: &Table) -> numerical_relativity::Result<Box<dyn InitialData>> {
        if DAMAGED.load(Relaxed) { Err(Error::eos("the table is broken")) } else { Ok(Box::new(Data)) }
    }
    let mut r = Registry::builtin().clone();
    r.as_owner("ext", |r| r.initial_data(InitialDataEntry::new("broken", broken).gpu(true))).unwrap();
    let text = "format = 4\ndefaults = \"0.16\"\nsystem = \"vacuum\"\n[grid]\nspacing = 0.5\npoints = 33\n[initial_data]\nkind = \"ext:broken\"\n[gauge]\neta = 2.0\n[evolution]\nt_end = 1.0\n[evolution.damping]\nkappa1 = 0.02\n[device]\nkind = \"gpu\"\ngpus = 2\n";
    let rf = numerical_relativity::run::runfile::parse_with(text, &r).unwrap();
    DAMAGED.store(true, Relaxed);
    let e = crate::multi::run::check(&rf, &r).unwrap_err();
    assert!(matches!(e, Error::Eos { .. }), "{e:?}");
}
