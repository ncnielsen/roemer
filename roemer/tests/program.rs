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

const FLAT: &str = "format = 4\ndefaults = \"0.16\"\nsystem = \"vacuum\"\n[grid]\nspacing = 0.5\npoints = 13\n[initial_data]\nkind = \"flat\"\n[gauge]\neta = 2.0\n[evolution]\nt_end = 0.3\n[evolution.damping]\nkappa1 = 0.02\n";

/// The same in the generalized harmonic system.
fn gh_flat() -> String {
    let t = FLAT.replace("[gauge]\neta = 2.0\n", "").replace("[evolution.damping]\nkappa1 = 0.02\n", "");
    t.replace("[evolution]", "[evolution]\nformulation = \"gh\"")
}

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
    let gh = gh_flat();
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
    let gh = gh_flat();
    let sgb = "format = 4\ndefaults = \"0.16\"\nsystem = \"scalar_gauss_bonnet\"\n[grid]\nspacing = 0.5\npoints = 17\n[scalar_gauss_bonnet]\nlambda = 0.0\nswitch_off = [1.4, 1.9]\n[initial_data]\nkind = \"kerr_schild\"\nmass = 1.0\n[evolution]\nt_end = 0.3\n[[excision]]\nbody = 1\nradius = 1.1\n";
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

/// An option that a command does not know, or that would have no effect, is refused by name before anything is read,
/// made or run; so is a command that does not exist. `cluster` says it of its own commands too.
#[test]
fn what_a_command_does_not_know_is_refused_by_name() {
    let d = folder("unknown");
    std::fs::write(d.join("a/x.toml"), FLAT).unwrap();
    let state = d.join("cluster");
    let refused = |args: &[&str], says: &str| {
        let o = Command::new(env!("CARGO_BIN_EXE_roemer")).args(args).current_dir(&d).env("ROEMER_CLUSTER_DIR", &state).env("CUDA_VISIBLE_DEVICES", "").env("HIP_VISIBLE_DEVICES", "").output().unwrap();
        let e = text(&o.stderr);
        assert_eq!((o.status.code(), text(&o.stdout).as_str()), (Some(2), ""), "{args:?}: {e}");
        assert!(e.contains(says) && e.contains("usage: roemer "), "{args:?}: {e}");
        let left = std::fs::read_dir(&d).unwrap().map(|f| f.unwrap().file_name().into_string().unwrap()).filter(|f| f != "a" && f != "b").collect::<Vec<_>>();
        assert!(left.is_empty(), "{args:?} made {left:?}");
    };
    for cmd in [
        &["run", "a/x.toml"][..], &["check", "a/x.toml"], &["convert", "a/x.toml"], &["extensions"], &["lorene-points", "a/x.toml"], &["fuka-points", "a/x.toml"],
        &["waves", "x.h5", "--mass", "1"], &["cce", "x.h5"], &["cce", "memory", "x.h5"], &["testbed", "linear-wave"], &["assist", "--listen", "127.0.0.1:0", "--from", "127.0.0.1"],
        &["cluster", "add", "j.toml"], &["cluster", "status"], &["cluster", "dispatch"], &["cluster", "collect"], &["cluster", "run"], &["cluster", "cancel", "j"], &["cluster", "retry", "j"],
        &["cluster", "migrate", "j"], &["cluster", "verify", "j"], &["cluster", "compare", "j"],
    ] {
        for option in ["--frobnicate", "-x"] {
            let at = if cmd[0] == "cluster" || cmd[..2.min(cmd.len())] == ["cce", "memory"] { 2 } else { 1 };
            for args in [[cmd, &[option]].concat(), [&cmd[..at], &[option], &cmd[at..]].concat()] {
                refused(&args, &format!("unknown option '{option}'"));
            }
        }
    }
    // an option of another command, one without effect, a missing or wrong value, a second file
    for (args, says) in [
        (&["check", "--out", "out", "a/x.toml"][..], "roemer check: unknown option '--out'"),
        (&["check", "--rerun", "a/x.toml"], "'--rerun'"),
        (&["check", "--prepare-ahead", "never", "a/x.toml"], "'--prepare-ahead'"),
        (&["convert", "--gpus", "2", "a/x.toml"], "'--gpus'"),
        (&["run", "--data", "a/x.toml"], "'--data'"),
        (&["run", "--rerun", "--from", "c.ckpt", "a/x.toml"], "--rerun has no effect with --from"),
        (&["run", "--from", "c.ckpt", "a/x.toml", "a/x.toml"], "exactly one run file"),
        (&["check", "--data", "--measure", "m.toml"], "need a run file"),
        (&["run", "a/x.toml", "--out"], "--out needs a value"),
        (&["run", "--gpus", "many", "a/x.toml"], "--gpus: all, a number"),
        (&["run", "--prepare-ahead", "often", "a/x.toml"], "--prepare-ahead often"),
        (&["run"], "give a run file"),
        (&["extensions", "all"], "'all'"),
        (&["testbed", "linear-waves"], "unknown testbed 'linear-waves'"),
        (&["testbed", "linear-wave", "--t-end", "soon"], "--t-end soon"),
        (&["testbed", "linear-wave", "--t-end", "2"], "--t-end 2 must be a whole number of --every 10"),
        (&["testbed", "linear-wave", "--rho", "0"], "--rho at least 1"),
        (&["testbed", "linear-wave", "--gauge", "none"], "--gauge none"),
        (&["waves", "x.h5"], "--mass M"),
        (&["waves", "x.h5", "y.h5", "--mass", "1"], "'y.h5'"),
        (&["cce", "x.h5", "--l-max", "2.5"], "--l-max 2.5"),
        (&["run", "--prepare-ahead", "always", "a/x.toml"], "none is given"),
        (&["--version", "--long"], "'--long'"),
        (&["run-all", "a/x.toml"], "unknown command 'run-all'"),
        (&["--rerun"], "unknown option '--rerun'"),
        (&["cluster"], "no command"),
        (&["cluster", "stop"], "unknown command 'stop'"),
        (&["cluster", "add"], "add needs a job's file"),
        (&["cluster", "status", "now"], "'now'"),
        (&["cluster", "run", "5m"], "run 5m"),
        (&["cluster", "verify", "j", "long"], "the minutes"),
    ] {
        refused(args, says);
    }
    let _ = std::fs::remove_dir_all(&d);
}

/// What was silent: an output about to be replaced that cannot be read or that belongs to another run file; a file that
/// `convert` has nothing to do for; a testbed whose files cannot be written; an end before a branch's start.
#[test]
fn what_is_replaced_or_not_written_is_said() {
    let d = folder("said");
    let run = |args: &[&str]| {
        let o = roemer(&d, args);
        (o.status.code(), text(&o.stdout), text(&o.stderr))
    };
    std::fs::write(d.join("a/good.toml"), FLAT).unwrap();
    std::fs::create_dir_all(d.join("out")).unwrap();
    std::fs::write(d.join("out/good.h5"), "not a file of a run").unwrap();
    let (c, o, _) = run(&["run", "--out", "out", "a/good.toml"]);
    assert!(c == Some(0) && o.contains("== good: replaces out/good.h5, which cannot be read"), "{o}");
    let (_, o, _) = run(&["run", "--out", "out", "a/good.toml"]);
    assert!(o.contains("skipped") && !o.contains("replaces"), "{o}");
    std::fs::write(d.join("a/good.toml"), FLAT.replace("points = 13", "points = 15")).unwrap();
    let (c, o, _) = run(&["run", "--out", "out", "a/good.toml"]);
    assert!(c == Some(0) && o.contains("== good: replaces out/good.h5 (completed to t = ") && o.contains("with other settings or input files"), "{o}");
    // nothing to convert
    let (c, o, _) = run(&["convert", "a/good.toml"]);
    assert!(c == Some(0) && o.contains("a/good.toml: nothing to convert"), "{o}");
    // a testbed's file cannot take its name where a folder stands
    std::fs::create_dir_all(d.join("bed/linear-wave_specified_rho1.csv")).unwrap();
    let (c, _, e) = run(&["testbed", "linear-wave", "--rho", "1", "--t-end", "1", "--every", "1", "--out", "bed"]);
    assert!(c == Some(3) && e.contains("could not be written"), "{e}");
    // a job whose files cannot be read was left out of the cluster's list
    std::fs::create_dir_all(d.join("cluster/jobs/broken")).unwrap();
    std::fs::write(d.join("cluster/jobs/broken/job.toml"), "name = ").unwrap();
    let o = Command::new(env!("CARGO_BIN_EXE_roemer")).args(["cluster", "status"]).env("ROEMER_CLUSTER_DIR", d.join("cluster")).output().unwrap();
    assert!(text(&o.stdout).contains("broken/job.toml") && text(&o.stdout).contains("this job is left out"), "{}", text(&o.stdout));
    // a misspelt key of a job was passed over, and the job ran without what it asks for
    std::fs::write(d.join("job.toml"), "name = \"j\"\ncommit = \"none\"\ncommand = \"true\"\nrequire = \"gpu\"\n").unwrap();
    let o = Command::new(env!("CARGO_BIN_EXE_roemer")).args(["cluster", "add"]).arg(d.join("job.toml")).env("ROEMER_CLUSTER_DIR", d.join("cluster")).output().unwrap();
    assert!(!o.status.success() && text(&o.stderr).contains("unknown field `require`"), "{}", text(&o.stderr));
    let _ = std::fs::remove_dir_all(&d);
}

/// `roemer check` says what the run's log says before the first step: about which star's box the shell of `constraints` lies
/// and an `r_out` beyond the level's points.
#[test]
fn check_says_where_the_shells_lie() {
    let d = folder("shells");
    let star = |x: &str| format!("[[initial_data.star]]\nk = 100.0\nrho_c = 1.28e-3\nposition = [{x}, 0.0, 0.0]\n");
    let file = |grid: &str, stars: &str, observe: &str| format!("format = 4\ndefaults = \"0.16\"\nsystem = \"fluid\"\n[grid]\nspacing = 1.0\npoints = 41\nlevels = 2\n{grid}\n[initial_data]\nkind = \"stars\"\n[fluid.eos]\nkind = \"gamma_law\"\ngamma = 2.0\n[fluid.atmosphere]\nrho_atm = 1e-10\n[gauge]\neta = 2.0\n{stars}[evolution]\nt_end = 1.0\n[evolution.damping]\nkappa1 = 0.02\n[[observe]]\nkind = \"constraints\"\nevery = 1.0\n{observe}\n");
    let chains = "[grid.chains]\nfirst_level = 2\npoints = 21";
    for (name, file, says) in [
        ("two", file(chains, &(star("-10.0") + &star("10.0")), ""), Some("two: note: [[observe 1]] constraints: level 2 has a box per star; the shell lies about the middle of star 1's box")),
        ("coarse", file(chains, &(star("-10.0") + &star("10.0")), "level = 1"), None),
        ("one", file("[grid.follow]\nbody = 1", &star("0.0"), ""), Some("one: note: [[observe 1]] constraints: the box of level 2 follows the star; the shell lies about its middle")),
        ("still", file("", &star("0.0"), ""), None),
        ("cut", file("", &star("0.0"), "r_out = 9.5"), Some("cut: note: [[observe 1]] constraints: r_out = 9.5 reaches beyond the points of level 2")),
    ] {
        std::fs::write(d.join(format!("a/{name}.toml")), file).unwrap();
        let o = roemer(&d, &["check", &format!("a/{name}.toml")]);
        let (out, err) = (text(&o.stdout), text(&o.stderr));
        assert_eq!(o.status.code(), Some(0), "{name}: {out}{err}");
        match says {
            Some(s) => assert!(out.contains(s), "{name}: {out}"),
            None => assert!(!out.contains("constraints:"), "{name}: {out}"),
        }
    }
    let _ = std::fs::remove_dir_all(&d);
}

/// `roemer check` has a part with suggestions, for every reader; a run says nothing of them.
#[test]
fn check_suggests_and_run_does_not() {
    let d = folder("suggests");
    std::fs::write(d.join("a/flat.toml"), FLAT).unwrap();
    std::fs::write(d.join("a/gh.toml"), gh_flat()).unwrap();
    let hole = "format = 4\ndefaults = \"0.18\"\nsystem = \"vacuum\"\n[grid]\nspacing = 1.0\npoints = 25\nlevels = 4\n[initial_data]\nkind = \"punctures\"\n[[initial_data.puncture]]\nbare_mass = 1.0\nposition = [0.0625, 0.0625, 0.0625]\n[gauge]\neta = 0.9\n[evolution]\nt_end = 26.0\n[evolution.damping]\nkappa1 = 0.02\n";
    std::fs::write(d.join("a/hole.toml"), hole).unwrap();
    let o = roemer(&d, &["check", "a/flat.toml", "a/gh.toml", "a/hole.toml"]);
    let out = text(&o.stdout);
    assert_eq!(o.status.code(), Some(0), "{out}{}", text(&o.stderr));
    for line in ["flat: no suggestions for this run\n", "flat:   roemer check has no advice on [boundary] fall_off, ", "gh: no suggestions: ", "hole: suggestions, ", "hole:   [boundary] fall_off = 3.0\n"] {
        assert!(out.contains(line), "{line}: {out}");
    }
    let o = roemer(&d, &["run", "a/flat.toml"]);
    assert_eq!(o.status.code(), Some(0), "{}", text(&o.stderr));
    assert!(!(text(&o.stdout) + &text(&o.stderr)).contains("suggest"));
    let _ = std::fs::remove_dir_all(&d);
}

/// `roemer check --data` weighs the stars and warns, without refusing, of each whose mass is not the one asked for.
#[test]
fn check_data_warns_of_a_star_of_another_mass() {
    let d = folder("masses");
    let star = |x: &str| format!("[[initial_data.star]]\nk = 100.0\nrho_c = 1.28e-3\nposition = [{x}, 0.0, 0.0]\n");
    let two = format!("format = 4\ndefaults = \"0.16\"\nsystem = \"fluid\"\n[grid]\nspacing = 2.0\npoints = 41\nlevels = 2\n[grid.chains]\nfirst_level = 2\npoints = 33\n[initial_data]\nkind = \"stars\"\n[fluid.eos]\nkind = \"gamma_law\"\ngamma = 2.0\n[fluid.atmosphere]\nrho_atm = 1e-10\n[gauge]\neta = 2.0\n{}{}[evolution]\nt_end = 1.0\n[evolution.damping]\nkappa1 = 0.02\n", star("-15.0"), star("15.0"));
    let one = "format = 4\ndefaults = \"0.16\"\nsystem = \"fluid\"\n[grid]\nspacing = 1.6\npoints = 25\n[initial_data]\nkind = \"tov\"\nrho_c = 1.28e-3\nk = 100.0\n[fluid.eos]\nkind = \"gamma_law\"\ngamma = 2.0\n[fluid.atmosphere]\nrho_atm = 1e-10\n[gauge]\neta = 2.0\n[evolution]\nt_end = 1.0\n[evolution.damping]\nkappa1 = 0.02\n".to_string();
    for (name, file, warnings) in [("two", two, 2), ("one", one, 0)] {
        std::fs::write(d.join(format!("a/{name}.toml")), file).unwrap();
        let o = roemer(&d, &["check", "--data", &format!("a/{name}.toml")]);
        let out = text(&o.stdout);
        assert_eq!(o.status.code(), Some(0), "{name}: {out}{}", text(&o.stderr));
        assert!(out.contains(&format!("{name}: star 1: rest mass asked for")), "{out}");
        assert_eq!(out.matches(&format!("{name}: warning: star ")).count(), warnings, "{out}");
        assert_eq!(out.matches("added together, not solved").count(), warnings, "{out}");
    }
    let _ = std::fs::remove_dir_all(&d);
}

/// The exit codes: 0 done, 1 refused before anything ran (or a command's own work failed), 3 a run failed (the others
/// were run). What went wrong is on stderr and none of it on stdout. (2: `what_a_command_does_not_know_is_refused_by_name`.)
#[test]
fn exit_codes_and_where_failures_are_said() {
    let d = folder("codes");
    std::fs::write(d.join("a/good.toml"), FLAT).unwrap();
    std::fs::write(d.join("a/bad.toml"), FLAT.replace("points = 13", "point = 13")).unwrap();
    let code = |args: &[&str], code: i32, says: &str| {
        let o = roemer(&d, args);
        let (out, err) = (text(&o.stdout), text(&o.stderr));
        assert_eq!(o.status.code(), Some(code), "{args:?}: {out}{err}");
        assert!(err.contains(says), "{args:?}: {err}");
        assert!(!out.contains("failed") && !out.contains("crashed"), "{args:?}: {out}");
    };
    code(&["check", "a/good.toml"], 0, "");
    code(&["check", "a/good.toml", "a/bad.toml"], 1, "a/bad.toml: ");
    code(&["run", "--out", "out", "a/good.toml", "a/bad.toml"], 1, "nothing run: ");
    assert!(!d.join("out").exists(), "something ran");
    code(&["waves", "none.h5", "--mass", "1"], 1, "roemer waves: none.h5");
    code(&["cce", "none.h5"], 1, "roemer cce: none.h5");
    code(&["lorene-points", "a/good.toml"], 1, "kind is not \"lorene\"");
    // a run that fails: its checkpoint cannot be written where a file stands
    std::fs::create_dir_all(d.join("out")).unwrap();
    std::fs::write(d.join("out/checkpoints"), "").unwrap();
    code(&["run", "--out", "out", "a/good.toml"], 3, "== good failed: ");
    std::fs::remove_file(d.join("out/checkpoints")).unwrap();
    code(&["run", "--out", "out", "--from", "none.ckpt", "a/good.toml"], 3, "== failed: good");
    code(&["run", "--out", "out", "a/good.toml"], 0, "");
    // (a dissipation far over its limit: not finite within a few steps)
    code(&["testbed", "linear-wave", "--rho", "1", "--t-end", "2", "--every", "1", "--ko", "1e6", "--out", "out"], 3, "ended at t = 1: non-finite state");
    let _ = std::fs::remove_dir_all(&d);
}

/// A program in the background, killed when the test ends, also when it fails.
struct Running(std::process::Child);

impl Running {
    fn kill(&mut self) {
        self.0.kill().unwrap();
        self.0.wait().unwrap();
    }
}

impl Drop for Running {
    fn drop(&mut self) {
        let _ = self.0.kill();
        let _ = self.0.wait();
    }
}

/// Two processes with one run: the second stops and says why, and the first is not disturbed. A killed one leaves nothing that stops the next, which goes on
/// from its checkpoint.
#[test]
fn a_run_is_computed_by_one_process() {
    let d = folder("one_process");
    // (minutes long, a checkpoint at every step)
    let long = FLAT.replace("t_end = 0.3", "t_end = 4000.0") + "[checkpoint]\nminutes = 1e-9\n";
    std::fs::write(d.join("a/x.toml"), long).unwrap();
    let args = ["run", "--out", "out", "a/x.toml"];
    let start = || {
        let log = std::fs::File::create(d.join("log")).unwrap();
        Running(Command::new(env!("CARGO_BIN_EXE_roemer")).args(args).current_dir(&d).env("CUDA_VISIBLE_DEVICES", "").env("HIP_VISIBLE_DEVICES", "").stdout(log.try_clone().unwrap()).stderr(log).spawn().unwrap())
    };
    let until = |what: &dyn Fn() -> bool| {
        let t0 = std::time::Instant::now();
        while !what() {
            assert!(t0.elapsed().as_secs() < 60, "{}", std::fs::read_to_string(d.join("log")).unwrap());
            std::thread::sleep(std::time::Duration::from_millis(20));
        }
    };
    let kept = d.join("out/checkpoints/x.ckpt.prev");
    let mut first = start();
    until(&|| kept.exists());
    let second = roemer(&d, &args);
    let said = text(&second.stdout) + &text(&second.stderr);
    assert_eq!(second.status.code(), Some(3), "{said}"); // (that of files)
    assert!(said.contains("another process is computing the run x in out"), "{said}");
    assert!(first.0.try_wait().unwrap().is_none(), "the first run goes on");
    first.kill();
    let mut third = start();
    until(&|| std::fs::read_to_string(d.join("log")).unwrap().contains("x: resuming at step "));
    third.kill();
    let _ = std::fs::remove_dir_all(&d);
}

/// A command does not write over a file that it reads, whatever name the file goes by: refused before anything is written.
#[test]
fn no_command_writes_over_its_own_input() {
    let d = folder("own_input");
    let lorene = "format = 4\ndefaults = \"0.16\"\nsystem = \"fluid\"\n[grid]\nspacing = 0.5\npoints = 13\n[initial_data]\nkind = \"lorene\"\nfile = \"l.values\"\n[fluid.eos]\nkind = \"from_data\"\n[fluid.atmosphere]\nrho_atm = 1e-10\n[gauge]\neta = 2.0\n[evolution]\nt_end = 1.0\n[evolution.damping]\nkappa1 = 0.02\n";
    for (f, t) in [("a/x.h5", "of a run"), ("a/l.toml", lorene), ("a/l.values", "the values"), ("a/p.toml", &lorene.replace("l.values", "l.points")), ("a/l.points", "the values"), ("a/h.toml", &lorene.replace("l.values", "h.h5")), ("a/h.h5", "the values"), ("a/good.toml", FLAT), ("a/run.h5", FLAT)] {
        std::fs::write(d.join(f), t).unwrap();
    }
    let all = || ["a/x.h5", "a/l.toml", "a/l.values", "a/p.toml", "a/l.points", "a/h.toml", "a/h.h5", "a/good.toml", "a/run.h5"].map(|f| std::fs::read(d.join(f)).unwrap());
    let before = all();
    let refused = |args: &[&str]| {
        let o = roemer(&d, args);
        let e = text(&o.stderr);
        assert!(o.status.code() == Some(1) && e.contains("nothing written: ") && e.contains("this command reads"), "{args:?}: {}{e}", text(&o.stdout));
        assert!(all() == before, "{args:?} wrote over a file");
    };
    let whole = d.join("a/x.h5");
    let mut names = vec!["a/x.h5", "./a/../a/x.h5", whole.to_str().unwrap()];
    #[cfg(unix)]
    {
        std::os::unix::fs::symlink("x.h5", d.join("a/link.h5")).unwrap();
        std::fs::hard_link(&whole, d.join("a/second.h5")).unwrap();
        names.extend(["a/link.h5", "a/second.h5"]);
    }
    for to in names {
        refused(&["waves", "a/x.h5", "--mass", "1", "--out", to]);
        refused(&["cce", "a/x.h5", "--l-max", "8", "--out", to]);
        refused(&["cce", "memory", "--out", to, "a/x.h5"]);
    }
    refused(&["lorene-points", "a/l.toml", "--out", "a/../a/l.toml"]);
    refused(&["lorene-points", "a/l.toml", "--out", "a/l.values"]);
    // (the default name of the points is that of the values with .points)
    refused(&["lorene-points", "a/p.toml"]);
    refused(&["check", "--measure", "./a/good.toml", "a/good.toml"]);
    // a run file and a run's data with the name of its output
    refused(&["run", "--out", "a", "a/run.h5"]);
    refused(&["run", "--out", "a", "a/h.toml"]);
    // another name is written
    let o = roemer(&d, &["lorene-points", "a/l.toml", "--out", "a/new.points"]);
    assert!(o.status.success() && d.join("a/new.points").exists(), "{}", text(&o.stderr));
    let _ = std::fs::remove_dir_all(&d);
}
