//! The pumping study as a `roemer` extension (roadmap 6x-g), tested through roemer's library, so the extension and
//! roemer cannot drift apart even though `roemer` builds it only with `--features pump`.
use numerical_relativity::extension::Extension;
use numerical_relativity_pump::extension::Pump;
use std::path::PathBuf;

const SMALL: &str = "amplitude = 0.01\nh = 0.5\nhalf = 8\nt_end = 0.5\nradii = 4, 5\nn_theta = 8\nadm_radius = 5.5\ninner_radii = 1\ncodes = nonlinear, linear\n";

fn temp(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("nr-pump-extension-{}-{name}", std::process::id()));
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
fn roemer_checks_converts_and_runs_through_the_extension() {
    let d = temp("cli");
    let f0 = d.join("small.run");
    std::fs::write(&f0, SMALL).unwrap();
    let ok = |args: &[&str]| {
        let code = roemer::cli::main_with(args.iter().map(|s| s.to_string()).collect(), &[&Pump]);
        format!("{code:?}") == format!("{:?}", std::process::ExitCode::SUCCESS)
    };
    assert!(ok(&["check", f0.to_str().unwrap()]));
    // without the extension the file is refused
    let code = roemer::cli::main_with(vec!["check".into(), f0.to_str().unwrap().into()], &[]);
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

/// Roadmap 3w-a: `roemer run` prepares the next file's initial data while the current one evolves. Forced with
/// `--prepare-ahead always` (the laptop has no GPU; `auto` overlaps only beside GPU runs), three small files give
/// the same bytes as one after another, and the extension prepares data only for a run that would solve them.
#[test]
fn preparing_ahead_gives_the_same_bytes() {
    let d = temp("ahead");
    let files: Vec<PathBuf> = ["0.01", "0.02", "0.015"]
        .iter()
        .enumerate()
        .map(|(k, a)| {
            let f = d.join(format!("p{k}.run"));
            std::fs::write(&f, SMALL.replace("amplitude = 0.01", &format!("amplitude = {a}"))).unwrap();
            f
        })
        .collect();
    let run = |mode: &str, out: &PathBuf| {
        let mut args = vec!["run".to_string(), "--prepare-ahead".into(), mode.into(), "--out".into(), out.to_str().unwrap().into()];
        args.extend(files.iter().map(|f| f.to_str().unwrap().to_string()));
        let code = roemer::cli::main_with(args, &[&Pump]);
        assert_eq!(format!("{code:?}"), format!("{:?}", std::process::ExitCode::SUCCESS), "{mode}");
    };
    let (seq, ahead) = (d.join("seq"), d.join("ahead"));
    // one thread: with several, parallel sums may change the last digit of a CPU measurement
    let one = rayon::ThreadPoolBuilder::new().num_threads(1).build().unwrap();
    one.install(|| {
        run("never", &seq);
        run("always", &ahead);
    });
    for k in 0..3 {
        for f in [format!("p{k}.csv"), format!("lin_p{k}.csv"), format!("p{k}.run")] {
            let (a, b) = (std::fs::read(seq.join(&f)).unwrap(), std::fs::read(ahead.join(&f)).unwrap());
            assert!(!a.is_empty() && a == b, "{f} differs when the initial data are prepared ahead");
        }
    }
    let (a, b) = (std::fs::read(seq.join("ffi_summary.csv")).unwrap(), std::fs::read(ahead.join("ffi_summary.csv")).unwrap());
    assert!(!a.is_empty() && a == b, "ffi_summary.csv differs");
    // summary.csv: the same except the wall-clock seconds in its last column
    let strip = |p: PathBuf| -> Vec<String> { std::fs::read_to_string(p).unwrap().lines().map(|l| l.rsplit_once(',').unwrap().0.to_string()).collect() };
    assert_eq!(strip(seq.join("summary.csv")), strip(ahead.join("summary.csv")));
    // the extension prepares only what a run would solve: nothing for a finished run, data for a new one
    let text = std::fs::read_to_string(&files[0]).unwrap();
    assert!(Pump.prepare("p0", &text, &seq).is_none(), "finished run: nothing to prepare");
    assert!(Pump.prepare("p0", &text, &d.join("fresh")).is_some_and(|r| r.is_ok()));
    assert!(Pump.prepare("p0", &SMALL.replace("codes = nonlinear, linear", "codes = linear"), &d.join("fresh")).is_none(), "linear only: no CTT data");
    let _ = std::fs::remove_dir_all(&d);
}
