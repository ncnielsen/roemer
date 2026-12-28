//! For every system: whatever it saves, it restores. A section that is written and not read fails by itself, without
//! being named here.

use super::*;
use crate::mesh::refinement_tree::RefinedTree;
use crate::run::runfile::RunFile;
use crate::run::{Restore, System, SystemKind};

fn run_file(text: &str) -> RunFile {
    crate::run::runfile::parse(text).unwrap()
}

fn checkpoint(sections: &[Section]) -> Checkpoint {
    let hex = |v: f64| format!("{:016x}", v.to_bits());
    let header = format!("[clock]\nstep = 3\nsteps = 9\nt0 = \"{}\"\ndt = \"{}\"\nt = \"{}\"\n", hex(0.0), hex(0.25), hex(0.75)).parse().unwrap();
    Checkpoint { header, sections: sections.to_vec() }
}

/// What a system loses between saving in `a` and saving again in `fresh`, which got the checkpoint. `encoded`: the
/// sections of numbers with an encoding of their own ([`lost`]).
fn lost_by(a: &mut dyn System, fresh: &mut dyn System, encoded: &[&str]) -> Vec<String> {
    let (saved, before) = (a.save().unwrap(), fresh.save().unwrap());
    assert!(!saved.is_empty());
    lost(&saved, &before, encoded, |given| {
        fresh.restore(&checkpoint(given), Restore::Resume).unwrap();
        fresh.save().unwrap()
    })
}

const NESTED: &str = "format = 4\ndefaults = \"0.16\"\nsystem = \"vacuum\"\n[grid]\npoints = 17\nspacing = 1.0\nlevels = 2\n[initial_data]\nkind = \"punctures\"\n[[initial_data.puncture]]\nbare_mass = 0.5\nposition = [0.13, 0.12, 0.11]\n[gauge]\neta = 2.0\n[evolution]\nt_end = 1.0\n[evolution.damping]\nkappa1 = 0.02\n";

fn vacuum() -> crate::run::VacuumTree {
    let rf = run_file(NESTED);
    let r = crate::run::runner::build(&rf).unwrap();
    crate::run::VacuumTree::new(&rf, r, None, "run")
}

/// A tree unlike the one at the start of the run: the finer box elsewhere, and an earlier state.
fn changed(r: &mut RefinedTree) {
    let h = r.levels[0][0].grid.h();
    r.levels[1][0].origin[0] += h;
    let coarse = r.levels[0][0].grid.raw().to_vec();
    r.set_older(1, 0, Some(coarse));
}

/// The equation of state of [`stars`] with neutrinos.
fn table(dir: &std::path::Path) -> std::path::PathBuf {
    use crate::hydro::eos::tabulated::{model::IdealModel, synthetic};
    let table = dir.join("table.h5");
    if !table.exists() {
        let mut t = synthetic(IdealModel { k: 100.0, gamma_c: 2.0, gamma_th: 1.75, a: 1e-3 }, [31, 11, 7], 1e-3);
        t.set_composition(crate::hydro::neutrinos::model_composition);
        t.write_stellarcollapse(&table, 0.0).unwrap();
    }
    table
}

fn stars(dir: &std::path::Path, neutrinos: &str, mhd: bool) -> crate::run::FluidTreeSystem {
    let (gas, eos) = match neutrinos {
        "" => ("k = 100.0\n", "kind = \"gamma_law\"\ngamma = 2.0\n".to_string()),
        _ => ("", format!("kind = \"tabulated\"\ntable = \"{}\"\ncold_temperature_mev = 0.001\natm_temperature_mev = 0.001\n[neutrinos]\n{neutrinos}\n", table(dir).display())),
    };
    let field = if mhd { "[fluid.magnetic]\nb_max = 1e-4\nn_s = 1\n" } else { "" };
    let rf = run_file(&format!("format = 4\ndefaults = \"0.16\"\nsystem = \"fluid\"\n[grid]\nspacing = 1.5\npoints = 17\nlevels = 2\n[initial_data]\nkind = \"tov\"\nrho_c = 1.28e-3\n{gas}[fluid.atmosphere]\nrho_atm = 1e-10\n[fluid.eos]\n{eos}{field}[gauge]\neta = 2.0\n[evolution]\nt_end = 1.0\n[evolution.damping]\nkappa1 = 0.02\n"));
    let mut ft = crate::run::runner::build_fluid_tree(&rf).unwrap();
    let physics = crate::run::registry::Registry::builtin().physics_of(&rf).unwrap();
    for (_, p) in &physics {
        p.setup_fluid(&mut ft, &rf).unwrap();
    }
    crate::run::FluidTreeSystem::new(&rf, ft, physics, "run", dir)
}

/// A star's tree, its fluid and its counters unlike those at the start.
fn changed_stars(s: &mut crate::run::FluidTreeSystem) {
    changed(&mut s.ft.tree);
    s.ft.budget.cells[0] = 7;
    s.ft.budget.outflow = 0.25;
    (s.ft.m1_fallbacks, s.ft.m1_failures) = (3, 2);
    s.tell_fall_back(0.5);
}

/// What the system of `kind` loses. A system added to [`SystemKind`] does not compile here until it has its line.
fn of(kind: SystemKind) -> Vec<String> {
    match kind {
        SystemKind::VacuumTree => {
            let mut a = vacuum();
            changed(&mut a.r);
            lost_by(&mut a, &mut vacuum(), &[])
        }
        SystemKind::PointStar => {
            let star = || {
                let rf = run_file("format = 4\ndefaults = \"0.16\"\nsystem = \"fluid\"\n[grid]\npoints = 25\nspacing = 1.0\n[initial_data]\nkind = \"tov\"\nrho_c = 1.28e-3\nk = 100.0\n[fluid.eos]\nkind = \"gamma_law\"\ngamma = 2.0\n[fluid.atmosphere]\nrho_atm = 1e-10\n[gauge]\neta = 2.0\n[evolution]\nt_end = 1.0\n[evolution.damping]\nkappa1 = 0.02\n");
                crate::run::PointStar::of(&rf).unwrap()
            };
            lost_by(&mut star(), &mut star(), &[])
        }
        SystemKind::FluidTree => {
            let dir = std::env::temp_dir().join(format!("state_every_system_{}", std::process::id()));
            std::fs::create_dir_all(&dir).unwrap();
            table(&dir);
            // (a star of a table takes seconds to solve: the four at the same time)
            let one = &|(neutrinos, mhd): (&str, bool)| {
                let mut a = stars(&dir, neutrinos, mhd);
                changed_stars(&mut a);
                let names: Vec<String> = a.save().unwrap().into_iter().map(|s| s.name).collect();
                (names, lost_by(&mut a, &mut stars(&dir, neutrinos, mhd), &["m1.counters"]))
            };
            let four = [("", false), ("", true), ("scheme = \"leakage\"", false), ("scheme = \"m1\"", false)];
            let found: Vec<_> = std::thread::scope(|s| four.map(|c| s.spawn(move || one(c))).map(|t| t.join().unwrap()).into());
            let names: std::collections::BTreeSet<_> = found.iter().flat_map(|f| f.0.iter().cloned()).collect();
            let all = found.into_iter().flat_map(|f| f.1).collect();
            std::fs::remove_dir_all(&dir).ok();
            // every array of the fluid was there in one of the four
            for k in crate::hydro::fluid_cells::Kept::of_matter(true, true).into_iter().chain(crate::hydro::fluid_cells::Kept::of_neutrinos(true, true)) {
                assert!(names.contains(k.section()), "{k:?}");
            }
            all
        }
        SystemKind::SingleGrid => {
            let grid = |amplitude: f64| {
                let mut g = crate::spacetime::z4c_grid::Z4cGrid::new(9, 0.5, crate::spacetime::z4c_grid::Z4cBoundary::Periodic);
                g.fill_from_adm(|x| ([1.0 + amplitude * x[0].sin(), 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], 1.0, [0.0; 3]));
                crate::run::simulation::CpuZ4c::from_params(g, Default::default(), crate::run::simulation::Integrator::Rk4, 0.1)
            };
            let (mut ea, mut eb) = (grid(1e-3), grid(0.0));
            let mut a = crate::run::systems::single_grid::SingleGrid::new(&mut ea, Vec::new(), 1, 4, vec![2.5], String::new());
            let mut b = crate::run::systems::single_grid::SingleGrid::new(&mut eb, Vec::new(), 1, 4, vec![2.5], String::new());
            // (the caller's own numbers go back to the caller, `Simulation::resumed_meta`, and not into the system)
            let mut all = lost_by(&mut a, &mut b, &["simulation.meta"]);
            all.retain(|l| !l.starts_with("simulation.meta"));
            all
        }
        SystemKind::Cosmology => {
            let universe = || {
                let rf = run_file("format = 4\ndefaults = \"0.16\"\nsystem = \"cosmology\"\n[grid]\npoints = 14\nspacing = 0.4487989505128276\n[boundary]\nkind = \"periodic\"\n[initial_data]\nkind = \"curvature_perturbation\"\na_zeta = 1e-3\nsigma = 0.3\nk_star = 1.0\nh0 = 5.0\nseed = 4\n[evolution]\nt_end = 0.3\ndissipation = 0.02\nformulation = \"z4c\"\n[evolution.damping]\nkappa1 = 0.02\n");
                crate::spacetime::cosmology::run::CosmoSystem::new(&rf).unwrap()
            };
            lost_by(&mut universe(), &mut universe(), &[])
        }
        SystemKind::Ext("gh") => {
            let hole = || {
                let rf = crate::spacetime::gh::runfile::parse("format = 4\ndefaults = \"0.16\"\nsystem = \"vacuum\"\n[grid]\npoints = 29\nspacing = 0.8\nlevels = 2\n[initial_data]\nkind = \"kerr_schild\"\nmass = 0.8\nkerr_a = 0.3\nposition = [0.0, 0.0, 0.0]\n[evolution]\nformulation = \"gh\"\nt_end = 1.0\n[[excision]]\nbody = 1\nradius = 1.1\n").unwrap();
                let tree = crate::spacetime::gh::run::build(&rf).unwrap();
                crate::spacetime::gh::run::GhSystem::new(&rf, tree, None)
            };
            let mut a = hole();
            changed_gh(&mut a.tree);
            lost_by(&mut a, &mut hole(), &["gh.layout", "gh.excision"])
        }
        SystemKind::Ext("sgb") => {
            let hole = || {
                let rf = crate::spacetime::sgb::runfile::parse("format = 4\ndefaults = \"0.16\"\nsystem = \"scalar_gauss_bonnet\"\n[grid]\npoints = 29\nspacing = 0.4\nlevels = 2\n[scalar_gauss_bonnet]\nlambda = 0.05\nswitch_off = [1.3, 1.8]\n[initial_data]\nkind = \"kerr_schild\"\nmass = 1.0\nkerr_a = 0.5\n[evolution]\nt_end = 0.5\n[[excision]]\nbody = 1\nradius = 1.0\n").unwrap();
                let tree = crate::spacetime::sgb::run::build(&rf).unwrap();
                crate::spacetime::sgb::run::SgbSystem::new(&rf, tree, None)
            };
            let mut a = hole();
            changed_gh(&mut a.tree);
            lost_by(&mut a, &mut hole(), &["gh.layout", "gh.excision"])
        }
        SystemKind::Ext(other) => panic!("{other}: no test of its checkpoint"),
    }
}

fn changed_gh(tree: &mut crate::spacetime::gh::tree::GhTree) {
    let h = tree.levels[0][0].grid.h();
    tree.levels[1][0].grid.origin[0] += h;
    let coarse = tree.levels[0][0].grid.raw().to_vec();
    tree.levels[1][0].set_older(Some(coarse));
    let mut e = tree.excision().unwrap();
    e.radius += 0.0625;
    tree.set_excision(Some(e)).unwrap();
}

#[test]
fn every_system_restores_what_it_saves() {
    for kind in [SystemKind::VacuumTree, SystemKind::PointStar, SystemKind::SingleGrid, SystemKind::Cosmology, crate::spacetime::gh::run::KIND, crate::spacetime::sgb::run::KIND, SystemKind::FluidTree] {
        assert_eq!(of(kind), Vec::<String>::new(), "{kind:?}");
    }
}

/// The check itself: with each section of a tree left out of the restore in turn, it names that section.
#[test]
fn a_section_that_is_not_restored_is_named() {
    let mut a = vacuum();
    changed(&mut a.r);
    let saved = a.save().unwrap();
    for left_out in &saved {
        let mut fresh = vacuum();
        let before = fresh.save().unwrap();
        let found = lost(&saved, &before, &[], |given| {
            // the checkpoint with this section as a system without it has it
            let mut given = given.to_vec();
            for s in &mut given {
                if s.name == left_out.name {
                    s.payload = match &s.payload {
                        Payload::F64(v) => Payload::F64(vec![0.5; v.len()]),
                        Payload::Bytes(_) => return before.clone(),
                    };
                }
            }
            fresh.restore(&checkpoint(&given), Restore::Resume).unwrap();
            fresh.save().unwrap()
        });
        assert!(found.iter().any(|f| f == &format!("{}: saved, not restored", left_out.name)), "{}: {found:?}", left_out.name);
    }
}

/// A note that is written and whose `read` does nothing, as RW-8 feared it, and one that the test could not judge.
#[test]
fn a_note_that_is_not_read_is_found() {
    #[derive(Default)]
    struct Two {
        a: Vec<f64>,
        b: u8,
    }
    let all = || {
        vec![
            Saved::values("a", |t: &Two| vec![(None, &t.a[..])], |t: &mut Two| vec![&mut t.a[..]]),
            Saved::note("b", |t: &Two| Some(Payload::Bytes(vec![t.b])), |_, _| Ok(())),
        ]
    };
    let fresh = || Two { a: vec![0.0; 3], b: 0 };
    let again = |given: &[Section]| {
        let mut s = fresh();
        restore(&mut s, &all(), &checkpoint(given)).unwrap();
        save(&s, &all())
    };
    let before = save(&fresh(), &all());
    assert_eq!(lost(&save(&Two { a: vec![1.0; 3], b: 4 }, &all()), &before, &[], again), ["b: saved, not restored"]);
    assert_eq!(lost(&save(&Two { a: vec![1.0; 3], b: 0 }, &all()), &before, &[], again), ["b: the same in a fresh system: change it before saving"]);
}

#[test]
fn a_checkpoint_of_another_size_is_refused_by_name() {
    let mut s = vec![0.0; 3];
    let all = || vec![Saved::values("a", |t: &Vec<f64>| vec![(None, &t[..])], |t: &mut Vec<f64>| vec![&mut t[..]])];
    let e = restore(&mut s, &all(), &checkpoint(&[Section::f64("a", 1, vec![1.0; 4])])).unwrap_err();
    assert!(e.contains("a: 4 values where this run has 3"), "{e}");
    assert!(restore(&mut s, &all(), &checkpoint(&[])).unwrap_err().contains("no section a"));
    assert_eq!(s, [0.0; 3]);
}

#[test]
fn a_value_that_is_not_finite_is_named_with_its_box() {
    let mut s = vacuum();
    assert_eq!(s.non_finite(), None);
    s.r.levels[1][0].grid.raw_mut()[5] = f64::NAN;
    assert_eq!(s.non_finite().as_deref(), Some("tree.fields of box (1, 0)"));
}
