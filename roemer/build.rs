// Record the git commit the binary is built from (written into every result's provenance file): the environment's
// ROEMER_GIT_COMMIT when it is set (a build from a copy without git, e.g. a rented machine: pass the commit in),
// else git's, if the repository is this workspace's own; "unknown" when neither gives one (roemer then warns when a run
// starts). "-modified": a file that goes into the program differs from that commit.
use std::path::Path;
use std::process::Command;

/// What goes into the program, from the workspace's folder. Cargo looks at these files' times before every build and runs this
/// script again only when one is newer than its last answer.
const SOURCES: [&str; 13] = [
    "Cargo.toml", "Cargo.lock", "rust-toolchain.toml", ".cargo", "solver/Cargo.toml", "solver/src", "gpu/Cargo.toml", "gpu/src",
    "roemer/Cargo.toml", "roemer/build.rs", "roemer/src", "python/Cargo.toml", "python/src",
];

/// What git answers in the folder `at`. It asks for that folder's repository, whatever a git hook has set, and leaves the index as it is.
fn git(at: &Path, args: &[&str]) -> Option<String> {
    let mut c = Command::new("git");
    for v in ["GIT_DIR", "GIT_WORK_TREE", "GIT_INDEX_FILE"] {
        c.env_remove(v);
    }
    let o = c.arg("--no-optional-locks").args(args).current_dir(at).output().ok().filter(|o| o.status.success())?;
    Some(String::from_utf8(o.stdout).ok()?.trim().to_string())
}

/// The commit of the workspace `root`, if the repository is its own: a workspace without git may lie inside another repository.
fn commit_of(root: &Path) -> Option<String> {
    let top = git(root, &["rev-parse", "--show-toplevel"])?;
    if Path::new(&top).canonicalize().ok()? != root.canonicalize().ok()? {
        return None;
    }
    let commit = git(root, &["rev-parse", "--short=12", "HEAD"])?;
    // (the record of every move of HEAD: commits, resets and other branches; the index, without one. In a linked worktree they do
    // not lie in `.git`)
    let moves = ["logs/HEAD", "index"].iter().filter_map(|f| git(root, &["rev-parse", "--git-path", f])).map(|f| root.join(f)).find(|p| p.exists());
    let sources = SOURCES.iter().map(|s| root.join(s)).filter(|p| p.exists());
    for p in sources.chain(moves) {
        println!("cargo:rerun-if-changed={}", p.display());
    }
    let status = git(root, &[&["status", "--porcelain", "--untracked-files=no", "--"][..], &SOURCES].concat());
    Some(if status.is_some_and(|s| !s.is_empty()) { commit + "-modified" } else { commit })
}

fn main() {
    println!("cargo:rerun-if-env-changed=ROEMER_GIT_COMMIT");
    let given = std::env::var("ROEMER_GIT_COMMIT").ok().map(|c| c.trim().to_string()).filter(|c| !c.is_empty());
    // (cargo runs a build script in its package's folder)
    let here = std::env::current_dir().unwrap();
    let commit = given.or_else(|| commit_of(here.parent()?)).unwrap_or_else(|| "unknown".into());
    println!("cargo:rustc-env=NR_GIT_COMMIT={commit}");
}
