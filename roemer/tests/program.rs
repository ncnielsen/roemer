//! The `roemer` program from outside: what it prints, its exit codes, and what it refuses before anything runs.
#![cfg(feature = "cli")]
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

fn roemer(dir: &Path, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_roemer")).args(args).current_dir(dir).env("CUDA_VISIBLE_DEVICES", "").env("HIP_VISIBLE_DEVICES", "").output().unwrap()
}

fn text(b: &[u8]) -> String {
    String::from_utf8_lossy(b).into_owned()
}

fn folder(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("roemer_{name}_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    for s in ["a", "b"] {
        std::fs::create_dir_all(d.join(s)).unwrap();
    }
    d
}

const FLAT: &str = "format = 3\n[grid]\nspacing = 0.5\npoints = 13\n[initial_data]\nkind = \"flat\"\n[evolution]\nt_end = 0.3\n";

#[test]
fn help_and_version() {
    let d = std::env::temp_dir();
    for args in [&["--help"][..], &["-h"], &["run", "--help"], &["cluster", "--help"]] {
        let o = roemer(&d, args);
        assert_eq!((o.status.code(), text(&o.stderr).as_str()), (Some(0), ""), "{args:?}");
        assert!(text(&o.stdout).starts_with("usage: roemer "), "{args:?}: {}", text(&o.stdout));
    }
    for args in ["--version", "-V"] {
        let o = roemer(&d, &[args]);
        assert_eq!(o.status.code(), Some(0));
        assert!(text(&o.stdout).starts_with(&format!("roemer {}", env!("CARGO_PKG_VERSION"))), "{}", text(&o.stdout));
    }
    for args in [&[][..], &["no-such-command", "x"], &["run"]] {
        let o = roemer(&d, args);
        assert_eq!((o.status.code(), text(&o.stdout).as_str()), (Some(2), ""), "{args:?}");
        assert!(text(&o.stderr).contains("usage: roemer "), "{args:?}");
    }
}

/// Two files whose outputs would have one path: nothing runs, of either reader; one file given twice stays accepted.
#[test]
fn outputs_of_one_path_are_refused() {
    let d = folder("one_path");
    let gh = FLAT.replace("[evolution]", "[evolution]\nformulation = \"gh\"");
    for (x, y) in [(FLAT, FLAT), (FLAT, gh.as_str()), (gh.as_str(), gh.as_str())] {
        std::fs::write(d.join("a/x.toml"), x).unwrap();
        std::fs::write(d.join("b/x.toml"), y).unwrap();
        let o = roemer(&d, &["run", "--out", "out", "a/x.toml", "b/x.toml"]);
        let e = text(&o.stderr);
        assert_eq!(o.status.code(), Some(1), "{e}");
        assert!(e.contains("a/x.toml") && e.contains("b/x.toml") && e.contains("out/x.h5"), "{e}");
        assert!(!d.join("out").exists(), "something ran");
    }
    let o = roemer(&d, &["run", "--out", "out", "a/x.toml", "./a/../a/x.toml"]);
    assert_eq!(o.status.code(), Some(0), "{}{}", text(&o.stdout), text(&o.stderr));
    let _ = std::fs::remove_dir_all(&d);
}

/// `t_end` that is not a whole number of steps: `check` says where the run ends, for every reader, and the run too.
#[test]
fn the_end_that_is_reached_is_said() {
    let d = folder("end");
    let gh = FLAT.replace("[evolution]", "[evolution]\nformulation = \"gh\"");
    let sgb = "format = 3\n[grid]\nspacing = 0.5\npoints = 17\n[initial_data]\nkind = \"kerr_schild\"\nmass = 1.0\n[evolution]\nformulation = \"sgb\"\nt_end = 0.3\n[evolution.sgb]\nlambda = 0.0\n[excision]\nradius = 1.1\nswitch_off = [1.4, 1.9]\n";
    let end = "the run ends at t = 0.25 (t_end = 0.3 is not a whole number of steps of 0.125)";
    for (name, t) in [("main", FLAT), ("gh", &gh), ("sgb", sgb)] {
        let f = format!("a/{name}.toml");
        std::fs::write(d.join(&f), t).unwrap();
        let o = roemer(&d, &["check", &f]);
        assert!(o.status.success() && text(&o.stdout).contains(end), "{name}: {}{}", text(&o.stdout), text(&o.stderr));
        std::fs::write(d.join(&f), t.replace("t_end = 0.3", "t_end = 0.25")).unwrap();
        assert!(!text(&roemer(&d, &["check", &f]).stdout).contains("the run ends at"), "{name}");
    }
    std::fs::write(d.join("a/main.toml"), FLAT).unwrap();
    let o = roemer(&d, &["run", "--out", "out", "a/main.toml"]);
    assert!(text(&o.stdout).contains("ended at t = 0.25 (t_end = 0.3 is not a whole number"), "{}", text(&o.stdout));
    let _ = std::fs::remove_dir_all(&d);
}
