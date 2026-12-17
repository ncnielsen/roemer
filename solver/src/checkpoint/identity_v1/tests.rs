//! Tests of the version-1 identity: the frozen printers write the run file's `Debug` form (while the types' `Debug`
//! is still that of 0.9, compared directly; the golden-strings test `solver/tests/identity_v1_golden.rs` holds the
//! recorded strings for after), and the branch check moved from `runner/branch.rs`.
use super::*;

/// The printers equal the run file's `Debug` form for run files that use every type and every optional field:
/// follow, chains with a common region, adaptive refinement, puncture data with the spectral solver, XCTS black
/// holes and stars with an equation of state, TOV with a piecewise polytrope, boosted stars with a built-in table,
/// LORENE data, an extension's kind (an `Other` table with nested values), every gauge key, `[fluid]` with every
/// scheme and atmosphere key, observers with every key type.
#[test]
fn the_printers_equal_the_0_9_debug_form() {
    let texts = [
        "format = 2\n[grid]\nspacing = 0.5\npoints = 41\n[initial_data]\nkind = \"flat\"\n[evolution]\nt_end = 1.0\n",
        "format = 2\n[grid]\nspacing = 2.0\npoints = 25\nlevels = 4\nchains_from = 3\nchain_points = 13\ncommon_points = 33\ncentre = [0.5, -0.25, 0.0]\n[initial_data]\nkind = \"punctures\"\nsolver = \"spectral\"\nn_a = 24\nn_b = 20\nn_phi = 8\n[[initial_data.puncture]]\nmass = 0.5\nposition = [-3.0, 0.0, 0.0]\nmomentum = [0.0, 0.1, 0.0]\nspin = [0.0, 0.0, 0.05]\n[[initial_data.puncture]]\nmass = 0.5\nposition = [3.0, 0.0, 0.0]\n[gauge]\ninitial_lapse = \"pre-collapsed\"\nscheme = \"ccz4\"\nkappa1 = 0.05\nkappa2 = -0.5\neta = 1.0\n[evolution]\nt_end = 1.0\ndissipation = 0.3\ncourant = 0.3\ndevice = \"gpu\"\n[[observe]]\nkind = \"horizon\"\nevery = 0.5\nl_max = 4\nmax_separation = 5.0\nretry_shrink = 0.9\n[[observe]]\nkind = \"waves\"\nevery = 0.25\nradii = [10.0, 12.5]\nl_max = 3\n[[observe]]\nkind = \"fields\"\nevery = 1.0\nfields = [\"alpha\", \"chi\"]\nplane = \"xy\"\nstride = 2\n",
        "format = 2\n[grid]\nspacing = 0.8\npoints = 29\nlevels = 3\nadaptive = true\nregrid_every = 2\ncriterion = \"lapse_gradient\"\nthreshold = 0.05\nbuffer = 3\nmax_boxes = 4\n[initial_data]\nkind = \"punctures\"\n[[initial_data.puncture]]\nmass = 0.5\nposition = [-2.95, 0.05, 0.05]\n[[initial_data.puncture]]\nmass = 0.5\nposition = [2.95, 0.05, 0.05]\n[gauge]\nlapse = \"harmonic\"\nshift = \"harmonic\"\n[evolution]\nt_end = 1.6\n",
        "format = 2\n[grid]\nspacing = 0.5\npoints = 41\nlevels = 3\nfollow = \"mean\"\nfollow_from = 2\n[initial_data]\nkind = \"punctures\"\n[[initial_data.puncture]]\nmass = 0.5\nposition = [-1.05, 0.05, 0.05]\n[[initial_data.puncture]]\nmass = 0.5\nposition = [1.05, 0.05, 0.05]\n[evolution]\nt_end = 1.0\n",
        "format = 2\n[grid]\nspacing = 0.4\npoints = 25\nlevels = 3\n[initial_data]\nkind = \"xcts\"\nomega = [0.0, 0.0, 0.02]\nlapse_at_puncture = 0.3\ninitial_gauge = \"standard\"\n[[initial_data.black_hole]]\nmass = 0.5\nposition = [1.05, 0.05, 0.05]\nmomentum = [0.0, 0.1, 0.0]\n[evolution]\nt_end = 1.0\n",
        "format = 2\n[grid]\nspacing = 0.5\npoints = 41\n[initial_data]\nkind = \"xcts\"\n[initial_data.star]\nrho_c = 1.28e-3\n[fluid]\neos = \"sly\"\n[evolution]\nt_end = 1.0\n",
        "format = 2\n[grid]\nspacing = 0.5\npoints = 41\n[initial_data]\nkind = \"xcts\"\n[initial_data.star]\nrho_c = 1.28e-3\nk = 120.0\n[evolution]\nt_end = 1.0\nfluid_excision_lapse = 0.25\n",
        "format = 2\n[grid]\nspacing = 0.5\npoints = 41\n[initial_data]\nkind = \"tov\"\nrho_c = 1.28e-3\npressure_factor = 0.99\nvelocity = -0.05\nrho_atm = 1e-9\n[fluid]\ngamma_th = 1.8\nreconstruction = \"wenoz\"\nriemann = \"hllc\"\npositivity = true\nexcision_lapse = 0.3\n[fluid.eos]\nkind = \"piecewise\"\nk0 = 8.95e-2\ngammas = [1.357, 3.0]\ndensities = [2.0e-4]\n[fluid.atmosphere]\nthreshold = 10.0\nreset_below = 1e-6\ncold_below = 1e-5\npressure_floor = 1e-20\nprofile = { r0 = 10.0, power = 2.0 }\nfailed_recovery = \"keep_density\"\n[evolution]\nt_end = 1.0\ncowling = true\n",
        "format = 2\n[grid]\nspacing = 1.0\npoints = 41\nlevels = 2\nchains_from = 1\nchain_points = 21\n[initial_data]\nkind = \"stars\"\n[[initial_data.star]]\nrho_c = 1.28e-3\nposition = [-10.0, 0.0, 0.0]\nvelocity = [0.0, 0.05, 0.0]\n[[initial_data.star]]\nrho_c = 1.28e-3\nposition = [10.0, 0.0, 0.0]\n[fluid]\neos = \"sly\"\n[evolution]\nt_end = 1.0\n[fluid.atmosphere]\nprofile = { r0 = 20.0, power = 3 }\n[[observe]]\nkind = \"tracers\"\nevery = 0.5\ncount = 10\nintegrate_every = 2\n",
        "format = 2\n[grid]\nspacing = 2.0\npoints = 49\nlevels = 3\nchains_from = 2\nchain_points = 25\n[initial_data]\nkind = \"lorene\"\nfile = \"some/where/bns.lorene\"\nrho_atm = 1e-10\ninitial_gauge = \"standard\"\n[[initial_data.star_centre]]\nposition = [-15.0, 0.0, 0.0]\n[[initial_data.star_centre]]\nposition = [15.0, 0.0, 0.0]\n[evolution]\nt_end = 1.0\n[fluid]\nexcision_lapse = 0.0\n",
        "format = 2\n[grid]\nspacing = 0.5\npoints = 25\n[initial_data]\nkind = \"my_extension\"\namplitude = 1e-3\nname = \"a \\\"quoted\\\" name, with commas\"\nlist = [1, 2.5, \"x\", true]\n[initial_data.nested]\na = 1\nb = { c = [] }\n[evolution]\nt_end = 1.0\n",
        "format = 2\n[grid]\nspacing = 0.5\npoints = 25\nboundary = \"periodic\"\n[initial_data]\nkind = \"flat\"\n[gauge]\nlapse = \"frozen\"\nshift = \"frozen\"\n[evolution]\nt_end = 1.0\n[[observe]]\nkind = \"constraints\"\nevery = 0.2\nr_in = 1.5\nr_out = 2.2\nlevel = 1\n[[observe]]\nkind = \"fields\"\nevery = 0.5\nfields = [\"alpha\"]\nprecision = \"single\"\nplane = \"yz\"\nplane_at = 0.25\n",
    ];
    let mut n = 0;
    let reg = crate::registry::for_tests();
    for text in texts {
        let rf = match crate::runfile::parse_with(text, &reg) {
            Ok(rf) => rf,
            // (a combination the reader refuses is no identity: skip it, but say so)
            Err(e) => {
                println!("skipped (refused by the reader: {e}):\n{text}");
                continue;
            }
        };
        assert_eq!(run_file(&rf), format!("{rf:?}"), "{text}");
        let mut c = rf.clone();
        c.evolution.device = "cpu".into();
        let mut g = rf.clone();
        g.evolution.device = "gpu".into();
        assert_eq!(forms(&rf), [format!("{c:?}"), format!("{g:?}")]);
        for o in &rf.observe {
            assert_eq!(observe(o), format!("{o:?}"));
        }
        n += 1;
    }
    println!("{n} of {} run files: the frozen printers write the Debug form", texts.len());
    assert!(n == texts.len(), "too many of the test's run files were refused: {n}");
}

/// The identity holds no device (interface review A3): the same for `device = "cpu"` and "gpu", and it accepts
/// what earlier releases wrote on either.
#[test]
fn matches_either_device() {
    let text = "format = 2\n[grid]\nspacing = 0.5\npoints = 41\n[initial_data]\nkind = \"tov\"\nrho_c = 1.28e-3\n[evolution]\nt_end = 1.0\n";
    let cpu = crate::runfile::parse(text).unwrap();
    let gpu = crate::runfile::parse(&text.replace("t_end = 1.0", "t_end = 1.0\ndevice = \"gpu\"")).unwrap();
    assert_eq!(forms(&cpu), forms(&gpu));
    assert!(matches(format!("{cpu:?}").as_bytes(), &gpu) && matches(format!("{gpu:?}").as_bytes(), &cpu));
    let other = crate::runfile::parse(&text.replace("t_end = 1.0", "t_end = 2.0")).unwrap();
    assert!(!matches(format!("{other:?}").as_bytes(), &cpu));
}

// ---- the branch check's tests, moved from runner/branch.rs

const BASE: &str = r#"
format = 2
[grid]
spacing = 1.0
points = 25
levels = 2
follow = 1
[initial_data]
kind = "tov"
rho_c = 1.28e-3
[evolution]
t_end = 1.5
[[observe]]
kind = "fluid"
every = 0.25
[[observe]]
kind = "tracers"
every = 0.5
count = 4
"#;

fn rf(text: &str) -> RunFile {
    crate::runfile::parse(text).unwrap()
}

#[test]
fn numerics_may_differ_layout_may_not() {
    let id = format!("{:?}", rf(BASE));
    let same = check_branch(&id, &rf(BASE)).unwrap();
    assert_eq!(same.courant, 0.25);
    assert_eq!(same.observe.len(), 2);
    assert_eq!(same.tracer_observers(), 1);
    assert!(same.same_observer(0, &rf(BASE).observe[0]));
    let numerics = BASE
        .replace("t_end = 1.5", "t_end = 3.0\ndissipation = 0.3\ncourant = 0.2\ndevice = \"gpu\"\n[fluid]\nriemann = \"hllc\"\npositivity = true\n[fluid.atmosphere]\nthreshold = 10.0\nreset_below = 1e-6\npressure_floor = 1e-20")
        .replace("[initial_data]", "[gauge]\neta = 0.5\nkappa1 = 0.05\n[initial_data]");
    let b = rf(&numerics);
    let o = check_branch(&id, &b).unwrap();
    assert_eq!(o.courant, 0.25);
    let changed_obs = BASE.replace("every = 0.25", "every = 0.5");
    let o = check_branch(&id, &rf(&changed_obs)).unwrap();
    assert!(!o.same_observer(0, &rf(&changed_obs).observe[0]) && o.same_observer(1, &rf(&changed_obs).observe[1]));
    let grid = check_branch(&id, &rf(&BASE.replace("points = 25", "points = 29"))).unwrap_err();
    assert!(grid.contains("[grid] differs (points, chain_points)"), "{grid}");
    let data = check_branch(&id, &rf(&BASE.replace("rho_c = 1.28e-3", "rho_c = 1.3e-3"))).unwrap_err();
    assert!(data.contains("[initial_data] differs"), "{data}");
    let cow = check_branch(&id, &rf(&BASE.replace("t_end = 1.5", "t_end = 1.5\ncowling = true"))).unwrap_err();
    assert!(cow.contains("cowling"), "{cow}");
    let ghost = check_branch(&id, &rf(&BASE.replace("t_end = 1.5", "t_end = 1.5\n[fluid]\nreconstruction = \"wenoz\""))).unwrap_err();
    assert!(ghost.contains("ghost cells (2 in the checkpoint, 4 here)"), "{ghost}");
    // between higher-order reconstructions: allowed
    let w = format!("{:?}", rf(&BASE.replace("t_end = 1.5", "t_end = 1.5\n[fluid]\nreconstruction = \"wenoz\"")));
    check_branch(&w, &rf(&BASE.replace("t_end = 1.5", "t_end = 1.5\n[fluid]\nreconstruction = \"ppm\""))).unwrap();
    // a checkpoint written on the GPU (the identity's device form) branches to a CPU run and back
    let gpu = BASE.replace("t_end = 1.5", "t_end = 1.5\ndevice = \"gpu\"");
    check_branch(&forms(&rf(&gpu))[1], &rf(BASE)).unwrap();
    check_branch(&forms(&rf(BASE))[0], &rf(&gpu)).unwrap();
}

#[test]
fn a_changed_excision_lapse_may_branch() {
    let with = |l: &str| rf(&BASE.replace("t_end = 1.5", &format!("t_end = 1.5\n[fluid]\nexcision_lapse = {l}")));
    let id = format!("{:?}", with("0.3"));
    check_branch(&id, &with("0.2")).unwrap();
    check_branch(&id, &rf(BASE)).unwrap();
    check_branch(&format!("{:?}", rf(BASE)), &with("0.25")).unwrap();
    assert_ne!(format!("{:?}", with("0.3")), format!("{:?}", with("0.2")), "the excision lapse is part of the identity");
}

#[test]
fn debug_forms_split_at_the_top_level() {
    let f = fields(r#"A { x: B { y: [1, 2], z: "a, \"b\" }" }, w: Some((1, 2)) }"#).unwrap();
    assert_eq!(f, [("x", r#"B { y: [1, 2], z: "a, \"b\" }" }"#), ("w", "Some((1, 2))")]);
    assert_eq!(items("[]").unwrap().len(), 0);
}
