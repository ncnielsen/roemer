//! What a user can depend on is kept in `tools/stable-interface/recorded/`: run-file keys and defaults, the program's commands
//! and options, checkpoint and output formats, the Python package. A difference fails here, by name; a planned one is recorded with
//! `python3 tools/stable-interface/inventory.py --record`. The Rust items are compared the same way with `--rust`, in the
//! automatic checks (`.github/workflows/ci.yml`), as that needs a build of the documentation.

use std::process::Command;

#[test]
fn the_interface_is_as_recorded() {
    let root = concat!(env!("CARGO_MANIFEST_DIR"), "/..");
    let run = Command::new("python3").arg(format!("{root}/tools/stable-interface/inventory.py")).arg("--check").output().expect("python3");
    let text = format!("{}{}", String::from_utf8_lossy(&run.stdout), String::from_utf8_lossy(&run.stderr));
    assert!(run.status.success(), "{text}");
    println!("{text}");
}
