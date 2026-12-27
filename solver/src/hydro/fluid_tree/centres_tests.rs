use crate::hydro::fluid_tree::stars::TrackedStar;
use crate::hydro::fluid_tree::FluidTree;

/// Stars at the given places on boxes of half-width 40 (spacing 2) and 20 (spacing 1) (Cowling is enough: only the initial state is read).
fn tree(places: &[[f64; 3]]) -> FluidTree {
    let mut t = "format = 4\ndefaults = \"0.16\"\nsystem = \"fluid\"\n[grid]\nspacing = 2.0\npoints = 41\nlevels = 2\n[initial_data]\nkind = \"stars\"\n[fluid.eos]\nkind = \"gamma_law\"\ngamma = 2.0\n[fluid.atmosphere]\nrho_atm = 1e-10\n[gauge]\neta = 2.0\n[evolution.damping]\nkappa1 = 0.02\n".to_string();
    for p in places {
        t += &format!("[[initial_data.star]]\nrho_c = 1.28e-3\nposition = {p:?}\n");
    }
    t += "[evolution]\nt_end = 1.0\ncowling = true\n";
    crate::run::runner::build_fluid_tree(&crate::run::runfile::parse(&t).unwrap()).unwrap()
}

fn star(position: [f64; 3]) -> TrackedStar {
    TrackedStar { position, radius: 10.0, rho_c: 1.28e-3 }
}

fn near(a: [f64; 3], b: [f64; 3], tol: f64) -> bool {
    (0..3).all(|k| (a[k] - b[k]).abs() < tol)
}

/// Stars that have moved further than their radius from where they began are found, which a centre taken near the last known place is
/// not; each keeps its name while it is the nearest; a merged pair is one body for both; and without any matter a star stays where it was.
#[test]
fn stars_are_found_wherever_they_have_gone() {
    let (a, b) = ([-14.0, 9.0, 0.0], [15.0, -8.0, 0.0]);
    let two = tree(&[a, b]);
    let began = [star([-34.0, 0.0, 0.0]), star([35.0, 0.0, 0.0])];
    assert!(two.centre_of_mass(began[0].position, 10.0, 1.28e-6).is_none(), "the old way would find it too: this tests nothing");
    let c = two.find_stars(&began, 1e-12);
    assert!(near(c[0], a, 0.3) && near(c[1], b, 0.3), "{c:?}");
    let swapped = two.find_stars(&[began[1], began[0]], 1e-12);
    assert_eq!(swapped, [c[1], c[0]]);
    let one = tree(&[[3.0, 2.0, 0.0]]);
    let c = one.find_stars(&began, 1e-12);
    assert!(near(c[0], [3.0, 2.0, 0.0], 0.3) && c[0] == c[1], "{c:?}");
    // an atmosphere so dense that nothing counts as a star
    assert_eq!(one.find_stars(&began, 1.0), [began[0].position, began[1].position]);
}
