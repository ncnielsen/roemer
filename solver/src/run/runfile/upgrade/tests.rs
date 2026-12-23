use super::*;

/// The keys move with their comments, in the order of the file; the result reads as the same run.
#[test]
fn keys_move_with_their_comments() {
    let v2 = r#"# a binary
format = 2   # the format

[grid]
spacing = 0.5
points = 49
levels = 4
# one chain per puncture
chains_from = 2
chain_points = 33   # per side

[initial_data]
kind = "xcts"
initial_gauge = "standard"
[[initial_data.black_hole]]
mass = 0.5
position = [3.0, 0.03, 0.03]
[[initial_data.black_hole]]
mass = 0.5
position = [-3.0, 0.03, 0.03]

[gauge]
# the damping
kappa1 = 0.05
initial_lapse = "pre-collapsed"   # ψ⁻²
scheme = "ccz4"

[evolution]
t_end = 10.0
device = "gpu"   # bit for bit

[[observe]]
kind = "track"
"#;
    let up = upgrade_2_to_3(v2).unwrap();
    assert!(up.notes.is_empty());
    let want = r#"# a binary
format = 3   # the format

[grid]
spacing = 0.5
points = 49
levels = 4

# one chain per puncture
[grid.chains]
from = 2
points = 33   # per side

[initial_data]
kind = "xcts"
[[initial_data.puncture]]
mass = 0.5
position = [3.0, 0.03, 0.03]
[[initial_data.puncture]]
mass = 0.5
position = [-3.0, 0.03, 0.03]

[gauge]
initial = "pre-collapsed"   # ψ⁻²

[evolution]
formulation = "ccz4"
t_end = 10.0

[evolution.damping]
# the damping
kappa1 = 0.05

[device]
kind = "gpu"   # bit for bit

[[observe]]
kind = "track"
"#;
    assert_eq!(up.text, want, "{}", up.text);
    assert_eq!(crate::run::runfile::parse(&up.text).unwrap(), crate::run::runfile::parse(v2).unwrap());
}

/// The adaptive keys become `[grid.adaptive]` (two renamed); a star's keys move to `[fluid]` and `radial_velocity`.
#[test]
fn adaptive_and_star_keys() {
    let v2 = "format = 2\n[grid]\nspacing = 0.5\npoints = 33\nlevels = 3\nadaptive = true\nregrid_every = 2\nregrid_from = 1\nthreshold = 0.05\n[initial_data]\nkind = \"punctures\"\n[[initial_data.puncture]]\nmass = 0.5\nposition = [0.05, 0.05, 0.05]\n[evolution]\nt_end = 1.0\n";
    let up = upgrade_2_to_3(v2).unwrap();
    assert!(up.text.contains("[grid.adaptive]\nevery = 2\nfrom = 1\nthreshold = 0.05\n"), "{}", up.text);
    assert_eq!(crate::run::runfile::parse(&up.text).unwrap(), crate::run::runfile::parse(v2).unwrap());
    let tov = "format = 2\n[grid]\nspacing = 0.5\npoints = 41\n[initial_data]\nkind = \"tov\"\nrho_c = 1.28e-3\nrho_atm = 1e-11\nvelocity = -0.01\n[evolution]\nt_end = 1.0\nfluid_excision_lapse = 0.3\n[fluid.atmosphere]\nthreshold = 10\n";
    let up = upgrade_2_to_3(tov).unwrap();
    assert!(up.text.contains("radial_velocity = -0.01") && up.text.contains("[fluid.atmosphere]\nrho_atm = 1e-11\nthreshold = 10\n") && up.text.contains("[fluid]\nexcision_lapse = 0.3\n"), "{}", up.text);
    assert_eq!(crate::run::runfile::parse(&up.text).unwrap(), crate::run::runfile::parse(tov).unwrap());
}

/// The two combinations that mean nothing: read from format 2 as before, left out of the text with a note.
#[test]
fn combinations_without_meaning() {
    let x = "format = 2\n[grid]\nspacing = 0.5\npoints = 41\nchain_points = 21\n[initial_data]\nkind = \"xcts\"\n[[initial_data.black_hole]]\nmass = 0.5\nposition = [0.05, 0.05, 0.05]\n[gauge]\ninitial_lapse = \"pre-collapsed\"\n[evolution]\nt_end = 1.0\n";
    let up = upgrade_2_to_3(x).unwrap();
    assert_eq!(up.notes.len(), 2, "{:?}", up.notes);
    assert!(!up.text.contains("initial =") && !up.text.contains("chain_points") && !up.text.contains("[gauge]"), "{}", up.text);
    let old = crate::run::runfile::parse(x).unwrap();
    assert!(old.gauge.pre_collapsed_lapse && old.grid.chain_points == 21);
    let new = crate::run::runfile::parse(&up.text).unwrap();
    assert!(!new.gauge.pre_collapsed_lapse && new.grid.chain_points == 41);
}

/// Wrong keys stay where they are, and format 3 names their new place.
#[test]
fn wrong_keys_stay_for_the_error() {
    let x = "format = 2\n[grid]\nspacing = 0.5\npoints = 41\nregrid_every = 3\n[initial_data]\nkind = \"flat\"\n[evolution]\nt_end = 1.0\n";
    let e = crate::run::runfile::parse(x).unwrap_err();
    assert!(e.contains("unknown key 'regrid_every'") && e.contains("[grid.adaptive] every"), "{e}");
    let e = crate::run::runfile::parse(&x.replace("format = 2", "format = 3")).unwrap_err();
    assert!(e.contains("[grid.adaptive] every"), "{e}");
}

/// `[device] out_of_core` becomes `ram_expansion`, in a format-2 file (which keeps the former name) and in a format-3 file
/// written with it: in its place, with its comment. The run and its checkpoint identities are those of the file without
/// the key, so the checkpoints of the original file resume with the upgraded one.
#[test]
fn ram_expansion_replaces_its_former_name() {
    let device = "[device]\n# the big run\nkind = \"gpu\"\nout_of_core = \"auto\"   # coarse boxes in host memory\nmemory_budget_gb = 16\n";
    let file = |format: u32, device: &str| format!("format = {format}\n[grid]\nspacing = 0.5\npoints = 33\nlevels = 2\n[initial_data]\nkind = \"tov\"\nrho_c = 1.28e-3\n[evolution]\nt_end = 1.0\n{device}[fluid.atmosphere]\nrho_atm = 1e-11\n");
    let want = file(3, &device.replace("out_of_core", "ram_expansion"));
    // format 2 reads its own name
    let v2 = file(2, device);
    assert_eq!(upgrade_2_to_3(&v2).unwrap().text, want);
    let new = crate::run::runfile::parse(&want).unwrap();
    assert!(new.evolution.gpu_memory.ram_expansion && new.evolution.gpu_memory.budget == Some(16_000_000_000));
    assert_eq!(crate::run::runfile::parse(&v2).unwrap(), new);
    // format 3 refuses it, and is rewritten
    let old = file(3, device);
    assert!(crate::run::runfile::parse(&old).unwrap_err().contains("[device] out_of_core is now called ram_expansion"));
    assert_eq!(rename_in_3(&old).unwrap().as_deref(), Some(want.as_str()));
    assert_eq!(rename_in_3(&want).unwrap(), None);
    assert!(rename_in_3(&old.replace("memory_budget_gb = 16", "ram_expansion = false")).unwrap_err().contains("both"));
    // neither name is in the checkpoint identities (versions 1 and 2)
    let plain = crate::run::runfile::parse(&file(3, "[device]\nkind = \"gpu\"\n")).unwrap();
    use crate::run::checkpoint::identity::Identity;
    assert_eq!(Identity::without_inputs(&new), Identity::without_inputs(&plain));
    assert_eq!(format!("{new:?}"), format!("{plain:?}"));
}
