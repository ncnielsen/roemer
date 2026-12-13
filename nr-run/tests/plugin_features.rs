//! Study plugins are compiled into nr-run only when their cargo feature is on, so a default build never compiles
//! them. This test builds nr-run with each plugin feature listed in Cargo.toml (`[package.metadata.nr-run]
//! plugins`), and with all of them, so drift in the package cannot break a plugin unnoticed (roadmap 6x-g).
//! The plugins' behaviour is tested in their own crates (e.g. the pump crate's tests/plugin.rs).
use std::path::Path;
use std::process::Command;

fn listed_plugins(manifest: &str) -> Vec<String> {
    let sec = manifest.split("[package.metadata.nr-run]").nth(1).expect("[package.metadata.nr-run] in nr-run/Cargo.toml");
    let line = sec.lines().find(|l| l.trim_start().starts_with("plugins")).expect("plugins = [...]");
    let list = &line[line.find('[').unwrap() + 1..line.rfind(']').unwrap()];
    list.split(',').map(|s| s.trim().trim_matches('"').to_string()).filter(|s| !s.is_empty()).collect()
}

#[test]
fn nr_run_builds_with_every_plugin_feature() {
    let dir = Path::new(env!("CARGO_MANIFEST_DIR"));
    let manifest = std::fs::read_to_string(dir.join("Cargo.toml")).unwrap();
    let plugins = listed_plugins(&manifest);
    assert!(!plugins.is_empty(), "no plugins listed");
    let features = manifest.split("\n[features]").nth(1).expect("[features]");
    for p in &plugins {
        assert!(features.lines().any(|l| l.trim_start().starts_with(&format!("{p} ="))), "plugin '{p}' has no cargo feature");
        assert!(std::fs::read_to_string(dir.join("src/lib.rs")).unwrap().contains(&format!("feature = \"{p}\"")), "plugin '{p}' is not registered in builtin_plugins()");
    }
    // a separate target folder: the outer `cargo test` holds the lock on the usual one
    let target = dir.join("../target/plugin-check");
    let cargo = std::env::var("CARGO").unwrap_or_else(|_| "cargo".into());
    let mut sets: Vec<String> = plugins.clone();
    if plugins.len() > 1 {
        sets.push(plugins.join(","));
    }
    for set in sets {
        let st = Command::new(&cargo)
            .args(["check", "-q", "-p", "nr-run", "--all-targets", "--features", &set])
            .env("CARGO_TARGET_DIR", &target)
            .current_dir(dir.join(".."))
            .status()
            .expect("cargo");
        assert!(st.success(), "nr-run does not build with --features {set}");
    }
}
