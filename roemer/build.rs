// Record the git commit the binary is built from (written into every result's provenance file): the environment's
// ROEMER_GIT_COMMIT when it is set (a build from a copy without git, e.g. a rented machine: pass the commit in),
// else git's; "unknown" when neither gives one (roemer then warns when a run starts).
fn main() {
    println!("cargo:rerun-if-env-changed=ROEMER_GIT_COMMIT");
    println!("cargo:rerun-if-changed=../.git/HEAD");
    println!("cargo:rerun-if-changed=../.git/index");
    if let Some(c) = std::env::var("ROEMER_GIT_COMMIT").ok().map(|c| c.trim().to_string()).filter(|c| !c.is_empty()) {
        println!("cargo:rustc-env=NR_GIT_COMMIT={c}");
        return;
    }
    let commit = std::process::Command::new("git")
        .args(["rev-parse", "--short=12", "HEAD"])
        .output()
        .ok()
        .filter(|o| o.status.success())
        .and_then(|o| String::from_utf8(o.stdout).ok())
        .map(|s| s.trim().to_string())
        .unwrap_or_else(|| "unknown".into());
    let dirty = commit != "unknown"
        && std::process::Command::new("git").args(["status", "--porcelain", "--untracked-files=no"]).output().ok().is_some_and(|o| o.status.success() && !o.stdout.is_empty());
    println!("cargo:rustc-env=NR_GIT_COMMIT={commit}{}", if dirty { "-modified" } else { "" });
}
