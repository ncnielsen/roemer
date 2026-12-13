//! The pumping study as an `nr-run` plugin (roadmap 6x-g), tested through nr-run's library, so the plugin and
//! nr-run cannot drift apart even though `nr-run` builds it only with `--features pump`.
use numerical_relativity::plugin::StudyPlugin;
use numerical_relativity_pump::plugin::Pump;
use std::path::PathBuf;

const SMALL: &str = "amplitude = 0.01\nh = 0.5\nhalf = 8\nt_end = 0.5\nradii = 4, 5\nn_theta = 8\nadm_radius = 5.5\ninner_radii = 1\ncodes = nonlinear, linear\n";

fn temp(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("nr-pump-plugin-{}-{name}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

#[test]
fn claims_its_formats_only() {
    assert!(Pump.claims(SMALL), "format 0");
    assert!(Pump.claims("format = 1\n[pump]\namplitude = 0.01\n"), "format 1");
    assert!(!Pump.claims("format = 2\n[grid]\nspacing = 1.0\n"), "format 2 belongs to the package");
    assert!(!Pump.claims("format = 3\n"), "unknown formats are not claimed");
}

#[test]
fn every_repository_run_file_checks() {
    let dir = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("runs/phase_d");
    let mut n = 0;
    for e in std::fs::read_dir(&dir).unwrap().flatten() {
        let p = e.path();
        if p.extension().is_some_and(|x| x == "run" || x == "toml") {
            let text = std::fs::read_to_string(&p).unwrap();
            assert!(Pump.claims(&text), "{}", p.display());
            Pump.check("x", &text).unwrap_or_else(|e| panic!("{}: {e}", p.display()));
            n += 1;
        }
    }
    assert!(n > 100, "only {n} run files found");
}

#[test]
fn nr_run_checks_converts_and_runs_through_the_plugin() {
    let d = temp("cli");
    let f0 = d.join("small.run");
    std::fs::write(&f0, SMALL).unwrap();
    let ok = |args: &[&str]| {
        let code = nr_run::main_with(args.iter().map(|s| s.to_string()).collect(), &[&Pump]);
        format!("{code:?}") == format!("{:?}", std::process::ExitCode::SUCCESS)
    };
    assert!(ok(&["check", f0.to_str().unwrap()]));
    // without the plugin the file is refused
    let code = nr_run::main_with(vec!["check".into(), f0.to_str().unwrap().into()], &[]);
    assert_ne!(format!("{code:?}"), format!("{:?}", std::process::ExitCode::SUCCESS));
    // format 0 -> format 1, and both run to the same bytes
    assert!(ok(&["convert", f0.to_str().unwrap()]));
    let f1 = d.join("small.toml");
    assert!(std::fs::read_to_string(&f1).unwrap().contains("format = 1"));
    let (o0, o1) = (d.join("out0"), d.join("out1"));
    // one thread: with several, parallel sums may change the last digit of a CPU measurement
    let one = rayon::ThreadPoolBuilder::new().num_threads(1).build().unwrap();
    one.install(|| {
        assert!(ok(&["run", "--out", o0.to_str().unwrap(), f0.to_str().unwrap()]));
        assert!(ok(&["run", "--out", o1.to_str().unwrap(), f1.to_str().unwrap()]));
    });
    for f in ["small.csv", "lin_small.csv"] {
        let (a, b) = (std::fs::read(o0.join(f)).unwrap(), std::fs::read(o1.join(f)).unwrap());
        assert!(!a.is_empty() && a == b, "{f} differs between format 0 and its conversion");
    }
    let _ = std::fs::remove_dir_all(&d);
}
