//! Extensions are compiled into the roemer program only when their cargo feature is on, so a default build never
//! compiles them. This test builds the roemer crate with each extension feature listed in Cargo.toml
//! (`[package.metadata.roemer] extensions`), and with all of them, so drift in the package cannot break an extension
//! unnoticed (roadmap 6x-g).
//! The extensions' behaviour is tested in their own crates (e.g. the pump crate's tests/extension.rs).
#![cfg(feature = "cli")]
use std::path::Path;
use std::process::Command;

fn listed_extensions(manifest: &str) -> Vec<String> {
    let sec = manifest.split("[package.metadata.roemer]").nth(1).expect("[package.metadata.roemer] in roemer/Cargo.toml");
    let line = sec.lines().find(|l| l.trim_start().starts_with("extensions")).expect("extensions = [...]");
    let list = &line[line.find('[').unwrap() + 1..line.rfind(']').unwrap()];
    list.split(',').map(|s| s.trim().trim_matches('"').to_string()).filter(|s| !s.is_empty()).collect()
}

#[test]
fn roemer_builds_with_every_extension_feature() {
    let dir = Path::new(env!("CARGO_MANIFEST_DIR"));
    let manifest = std::fs::read_to_string(dir.join("Cargo.toml")).unwrap();
    let extensions = listed_extensions(&manifest);
    assert!(!extensions.is_empty(), "no extensions listed");
    let features = manifest.split("\n[features]").nth(1).expect("[features]");
    for p in &extensions {
        assert!(features.lines().any(|l| l.trim_start().starts_with(&format!("{p} ="))), "extension '{p}' has no cargo feature");
        assert!(std::fs::read_to_string(dir.join("src/cli.rs")).unwrap().contains(&format!("feature = \"{p}\"")), "extension '{p}' is not registered in builtin_extensions()");
    }
    // a separate target folder: the outer `cargo test` holds the lock on the usual one
    let target = dir.join("../target/extension-check");
    let cargo = std::env::var("CARGO").unwrap_or_else(|_| "cargo".into());
    let mut sets: Vec<String> = extensions.clone();
    if extensions.len() > 1 {
        sets.push(extensions.join(","));
    }
    for set in sets {
        let st = Command::new(&cargo)
            .args(["check", "-q", "-p", "roemer", "--all-targets", "--features", &set])
            .env("CARGO_TARGET_DIR", &target)
            .current_dir(dir.join(".."))
            .status()
            .expect("cargo");
        assert!(st.success(), "roemer does not build with --features {set}");
    }
}
