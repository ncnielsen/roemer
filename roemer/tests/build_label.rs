//! The commit that `build.rs` writes into the program, in a small workspace of its own: after a commit, after an edit without one, and in a
//! folder that lies inside another repository.
use std::path::{Path, PathBuf};
use std::process::Command;

const SCRIPT: &str = include_str!("../build.rs");

fn done(c: &mut Command) -> String {
    let o = c.output().unwrap();
    let said = String::from_utf8_lossy(&o.stderr).into_owned();
    assert!(o.status.success(), "{c:?}: {said}");
    String::from_utf8_lossy(&o.stdout).trim().to_string() + &said
}

fn git(at: &Path, args: &[&str]) -> String {
    let mut c = Command::new("git");
    for v in ["GIT_DIR", "GIT_WORK_TREE", "GIT_INDEX_FILE"] {
        c.env_remove(v);
    }
    done(c.args(["-c", "user.name=t", "-c", "user.email=t@localhost", "-c", "commit.gpgsign=false"]).args(args).current_dir(at))
}

/// A workspace with this build script and a program that prints the label.
fn workspace(at: &Path) {
    let write = |f: &str, t: &str| {
        std::fs::create_dir_all(at.join(f).parent().unwrap()).unwrap();
        std::fs::write(at.join(f), t).unwrap();
    };
    write("Cargo.toml", "[workspace]\nresolver = \"2\"\nmembers = [\"roemer\", \"solver\"]\n");
    write("solver/Cargo.toml", "[package]\nname = \"solver\"\nversion = \"0.1.0\"\nedition = \"2024\"\n");
    write("solver/src/lib.rs", "pub const N: u8 = 1;\n");
    write("roemer/Cargo.toml", "[package]\nname = \"roemer\"\nversion = \"0.1.0\"\nedition = \"2024\"\n[dependencies]\nsolver = { path = \"../solver\" }\n");
    write("roemer/build.rs", SCRIPT);
    write("roemer/src/main.rs", "fn main() {\n    println!(\"{} {}\", env!(\"NR_GIT_COMMIT\"), solver::N > 0);\n}\n");
    write("README.md", "a text\n");
}

fn cargo(at: &Path, args: &[&str]) -> String {
    done(Command::new(env!("CARGO")).args(args).args(["--offline", "--manifest-path"]).arg(at.join("Cargo.toml")).current_dir(at).env("CARGO_TARGET_DIR", at.join("../target")).env_remove("ROEMER_GIT_COMMIT"))
}

/// Build, then the label that the program carries.
fn label(at: &Path) -> String {
    cargo(at, &["build"]);
    let said = done(&mut Command::new(at.join(format!("../target/debug/roemer{}", std::env::consts::EXE_SUFFIX))));
    said.split(' ').next().unwrap().to_string()
}

fn folder(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("roemer_{name}_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

#[test]
fn the_label_follows_edits_and_commits() {
    let d = folder("label");
    let w = d.join("w");
    workspace(&w);
    cargo(&w, &["generate-lockfile"]);
    git(&w, &["init", "-q"]);
    let commit = || {
        git(&w, &["add", "-A"]);
        git(&w, &["commit", "-q", "-m", "x"]);
        git(&w, &["rev-parse", "--short=12", "HEAD"])
    };
    let first = commit();
    assert_eq!(label(&w), first);
    // nothing to do, also after git has looked at the files: the script does not run again
    git(&w, &["status"]);
    let said = cargo(&w, &["build", "-v"]);
    assert!(said.contains("Fresh roemer") && !said.contains("Running"), "{said}");
    // an edit without a commit, in another crate and in this one
    for f in ["solver/src/lib.rs", "roemer/src/main.rs"] {
        let t = std::fs::read_to_string(w.join(f)).unwrap();
        std::fs::write(w.join(f), format!("{t}// edited\n")).unwrap();
        assert_eq!(label(&w), format!("{first}-modified"), "{f}");
        std::fs::write(w.join(f), t).unwrap();
        assert_eq!(label(&w), first, "{f}, taken back");
    }
    // a text that does not go into the program
    std::fs::write(w.join("README.md"), "another text\n").unwrap();
    std::fs::write(w.join("solver/src/lib.rs"), "pub const N: u8 = 2;\n").unwrap();
    assert_eq!(label(&w), format!("{first}-modified"));
    let second = commit();
    assert_ne!(first, second);
    assert_eq!(label(&w), second);
    std::fs::write(w.join("README.md"), "a third text\n").unwrap();
    assert_eq!(label(&w), second);
    // a linked worktree, whose `.git` is a file
    git(&w, &["worktree", "add", "-q", "-b", "other", "../linked"]);
    let linked = d.join("linked");
    assert_eq!(label(&linked), second);
    std::fs::write(linked.join("solver/src/lib.rs"), "pub const N: u8 = 3;\n").unwrap();
    assert_eq!(label(&linked), format!("{second}-modified"));
    let _ = std::fs::remove_dir_all(&d);
}

/// A copy without git inside another repository has no commit of its own: that repository's is not taken.
#[test]
fn the_commit_of_an_enclosing_repository_is_not_taken() {
    let d = folder("enclosed");
    std::fs::write(d.join("notes.txt"), "of somebody else\n").unwrap();
    git(&d, &["init", "-q"]);
    git(&d, &["add", "notes.txt"]);
    git(&d, &["commit", "-q", "-m", "x"]);
    let w = d.join("copy");
    workspace(&w);
    assert_eq!(label(&w), "unknown");
    let _ = std::fs::remove_dir_all(&d);
}
