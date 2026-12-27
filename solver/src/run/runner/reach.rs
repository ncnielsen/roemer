//! How far out a box's spheres and shells may lie: checked when a run file is read, so that no sphere takes values
//! from points where the grid has none (they are zero there, without a word).

use super::{half_width, key_f64};
use crate::mesh::refinement_tree::RefinedTree;
use crate::run::runfile::{ObserveSpec, RunFile};
use crate::spacetime::z4c_grid::{ADM_MARGIN, PSI4_MARGIN};

/// The largest radius at `margin` cells from the faces of the coarsest box of `rf` (a hair more, for the rounding of
/// radii written as decimal numbers).
fn limit(rf: &RunFile, margin: f64) -> f64 {
    let g = &rf.grid;
    ((g.points - 1) as f64 / 2.0 - margin + 1e-9) * g.spacing
}

/// The default radius of an observer's sphere: 0.8 × `half`, or `margin` cells from the face where that is less.
fn default_radius(half: f64, h: f64, margin: f64) -> f64 {
    (0.8 * half).min(half - margin * h)
}

/// The radius of an `adm` observer on a box of half-width `half` and spacing `h`.
pub(crate) fn adm_radius(o: &ObserveSpec, half: f64, h: f64) -> f64 {
    key_f64(o, "radius", default_radius(half, h, ADM_MARGIN))
}

/// The radius of Ψ₄'s sphere on such a box, where none is given.
pub(crate) fn psi4_radius(half: f64, h: f64) -> f64 {
    default_radius(half, h, PSI4_MARGIN)
}

/// The finest level whose first box holds a sphere of Ψ₄ of radius `rad` (centred like level 0); level 0 if none does
/// (the radii were checked against it).
pub(crate) fn waves_level(r: &RefinedTree, rad: f64) -> usize {
    (0..r.levels.len()).rev().find(|&l| rad <= half_width(r, l) - (PSI4_MARGIN - 1e-9) * r.levels[l][0].grid.h() && r.levels[l][0].origin == r.levels[0][0].origin).unwrap_or(0)
}

/// The spheres of `rf`'s `waves`, `psi4` and `adm` observers with the margin each needs: (observer, radius, cells).
fn spheres(rf: &RunFile) -> Vec<(usize, f64, f64)> {
    let g = &rf.grid;
    let half0 = (g.points - 1) as f64 / 2.0 * g.spacing;
    let mut all = Vec::new();
    // (a cosmological run has observers of its own)
    if crate::spacetime::cosmology::run::is_cosmological(rf) {
        return all;
    }
    for (i, o) in rf.observe.iter().enumerate() {
        match o.kind.as_str() {
            "waves" => match o.keys.get("radii").and_then(|v| v.as_array()) {
                Some(a) => all.extend(a.iter().map(|v| (i, v.as_float().or(v.as_integer().map(|x| x as f64)).unwrap_or(f64::NAN), PSI4_MARGIN))),
                None => all.push((i, psi4_radius(half0, g.spacing), PSI4_MARGIN)),
            },
            "psi4" => all.push((i, key_f64(o, "radius", psi4_radius(half0, g.spacing)), PSI4_MARGIN)),
            "adm" => all.push((i, adm_radius(o, half0, g.spacing), ADM_MARGIN)),
            _ => {}
        }
    }
    all
}

/// The spheres of `rf` nearer to the face of the coarsest level than their margin, one message each. A file is
/// refused for the first; the run of a run file changed in code says them in its log.
pub(crate) fn too_near(rf: &RunFile) -> Vec<String> {
    let g = &rf.grid;
    let half0 = (g.points - 1) as f64 / 2.0 * g.spacing;
    spheres(rf)
        .into_iter()
        .filter(|&(_, rad, margin)| !(rad <= limit(rf, margin)))
        .map(|(i, rad, margin)| {
            let (kind, most) = (&rf.observe[i].kind, half0 - margin * g.spacing);
            let what = if kind == "adm" { "∂γ" } else { "Ψ₄" };
            match most > 0.0 {
                true => format!("[[observe {}]] {kind}: the sphere of radius {rad} must lie {margin} cells inside the coarsest level (half-width {half0}), at most at {most}: nearer to its face there is no {what}, and it would be taken as zero", i + 1),
                false => format!("[[observe {}]] {kind}: the coarsest level ({} points a side) is too small for a sphere {margin} cells inside it", i + 1, g.points),
            }
        })
        .collect()
}

/// What a run file may not have: spheres that leave the coarsest level, no radius at all, and shells of
/// `constraints` without a grid point.
pub(super) fn check(rf: &RunFile) -> Result<(), String> {
    let g = &rf.grid;
    let periodic = g.periodic && !crate::spacetime::cosmology::run::is_cosmological(rf);
    for (i, o) in rf.observe.iter().enumerate().filter(|_| periodic) {
        // (the horizon is a surface of its own neighbourhood; these stand for the field far from a lone source)
        if matches!(o.kind.as_str(), "adm" | "psi4" | "waves") {
            return Err(format!("[[observe {}]] {}: a periodic box has no far field, its sources repeat in every direction: leave the observer out, or give [boundary] another kind", i + 1, o.kind));
        }
        if let Some(k) = ["r_in", "r_out"].iter().find(|k| o.kind == "constraints" && o.number(k).is_some_and(|r| **k == "r_out" || r != 0.0)) {
            return Err(format!("[[observe {}]] constraints: {k} does nothing in a periodic box, where the norms are over every point: leave it out", i + 1));
        }
    }
    for (i, rad, _) in spheres(rf) {
        // (one cell: the interpolation's)
        if !(rad > 0.0 && rad < limit(rf, 1.0)) {
            return Err(format!("[[observe {}]] {}: the sphere of radius {rad} does not lie inside the coarsest level (half-width {})", i + 1, rf.observe[i].kind, (g.points - 1) as f64 / 2.0 * g.spacing));
        }
    }
    for (i, o) in rf.observe.iter().enumerate() {
        if o.kind == "waves" && o.keys.get("radii").and_then(|v| v.as_array()).is_some_and(|a| a.is_empty()) {
            return Err(format!("[[observe {}]] waves: radii is empty: give at least one radius", i + 1));
        }
        // (with n points in cos θ and 2n in φ the products of two modes up to l_max are integrated exactly from
        // n = l_max + 1 on; with fewer the modes mix)
        let (least, why) = match o.kind.as_str() {
            "waves" => (o.integer_or_default("l_max") + 1, "the modes up to l_max would mix"),
            "psi4" => (3, "the modes l = 2 would mix"),
            _ => (1, "there would be no point"),
        };
        if let Some(n) = o.integer("n_theta").filter(|&n| n < least) {
            return Err(format!("[[observe {}]] {}: n_theta = {n} is too few points: at least {least}, or {why}", i + 1, o.kind));
        }
        if o.kind == "constraints" && !periodic && !crate::spacetime::cosmology::run::is_cosmological(rf) {
            shell(rf, o).map_err(|e| format!("[[observe {}]] constraints: {e}", i + 1))?;
        }
    }
    Ok(())
}

/// Whether the shell of `constraints` lies about the middle of the first box of its level, as in vacuum: in a run of two
/// or more stars of fluid (the first box is star 1's where each has its own), and of one star whose box follows it. One
/// star whose boxes stand still keeps the grid's centre.
pub(crate) fn about_a_star(rf: &RunFile) -> bool {
    let follows = rf.grid.follow.is_some() || rf.grid.chains_from.is_some();
    rf.initial_data.is_star() && rf.initial_data.star_positions().len() > if follows { 0 } else { 1 }
}

/// What the run's log says of the `constraints` shells: about which star one lies, where each star has its own box, and
/// those whose given `r_out` reaches beyond the level's points (the norm is over the part inside, a cube where the
/// shell is larger than the box).
pub(crate) fn cut_shells(rf: &RunFile) -> Vec<String> {
    let g = &rf.grid;
    let mut found = Vec::new();
    for (i, o) in rf.observe.iter().enumerate().filter(|(_, o)| o.kind == "constraints") {
        let l = o.integer("level").unwrap_or(g.levels).clamp(1, g.levels) - 1;
        let moves = g.chains_from.or(g.follow.map(|_| g.follow_from)).is_some_and(|from| l >= from);
        if moves && about_a_star(rf) {
            let (n, k, l) = (rf.initial_data.star_positions().len(), i + 1, l + 1);
            found.push(match n {
                1 => format!("[[observe {k}]] constraints: the box of level {l} follows the star; the shell lies about its middle and moves with it"),
                _ if g.chains_from.is_some() => format!("[[observe {k}]] constraints: level {l} has a box per star; the shell lies about the middle of star 1's box and moves with it (once the boxes have merged, about the merged box)"),
                _ => format!("[[observe {k}]] constraints: the box of level {l} moves; the shell lies about its middle and moves with it"),
            });
        }
        if let Some(r_out) = o.number("r_out")
            && g.adaptive.as_ref().is_none_or(|a| l < a.settings.from)
        {
            let ends = half_of(rf, l) - 4.0 * g.spacing / (1u64 << l) as f64;
            if r_out > ends * (1.0 + 1e-9) {
                found.push(format!("[[observe {}]] constraints: r_out = {r_out} reaches beyond the points of level {}, which end at {ends} from its box's centre: the norms cover the part inside only", i + 1, l + 1));
            }
        }
    }
    found
}

/// The half-width of a box of level `l` as laid out at the start.
fn half_of(rf: &RunFile, l: usize) -> f64 {
    let g = &rf.grid;
    let points = if g.chains_from.is_some_and(|c| l >= c) { g.chain_points } else { g.points_of_level(l) };
    (points - 1) as f64 / 2.0 * g.spacing / (1u64 << l) as f64
}

/// A shell without a grid point has no constraints to report.
fn shell(rf: &RunFile, o: &ObserveSpec) -> Result<(), String> {
    let g = &rf.grid;
    let l = o.integer("level").unwrap_or(g.levels).clamp(1, g.levels) - 1;
    let r_in = o.number_or_default("r_in");
    if let Some(r_out) = o.number("r_out")
        && r_in >= r_out
    {
        return Err(format!("r_in = {r_in} and r_out = {r_out}: no point lies in this shell"));
    }
    // (the boxes of adaptive levels are only known at run time: a shell without points gives NaN there)
    if g.adaptive.as_ref().is_some_and(|a| l >= a.settings.from) {
        return Ok(());
    }
    let h = g.spacing / (1u64 << l) as f64;
    let half = half_of(rf, l);
    if o.number("r_out").is_none() && r_in >= 0.8 * half {
        return Err(format!("r_in = {r_in} is not below r_out, by default 0.8 of the half-width of level {} ({half}): give r_out, or a coarser level", l + 1));
    }
    // the constraints are taken four points inside the box; its corners are the points farthest out
    if r_in >= 3f64.sqrt() * (half - 4.0 * h) {
        return Err(format!("r_in = {r_in} lies outside level {} (half-width {half}): no point lies in this shell; choose a coarser level", l + 1));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use crate::run::runfile::parse;
    use crate::run::runner::{build, validate};

    /// 25 points at 0.4: half-width 4.8; levels 2 and 3 of half-width 2.4 and 1.2.
    const HOLE: &str = "format = 4\ndefaults = \"0.16\"\nsystem = \"vacuum\"\n[grid]\nspacing = 0.4\npoints = 25\nlevels = 3\n[initial_data]\nkind = \"punctures\"\n[[initial_data.puncture]]\nbare_mass = 1.0\nposition = [0.05, 0.05, 0.05]\n[gauge]\ninitial = \"pre_collapsed\"\neta = 2.0\n[evolution]\nt_end = 0.4\n[evolution.damping]\nkappa1 = 0.02\n[[observe]]\nevery = 0.2\n";

    /// Spheres too near the coarsest box's face, and shells without a point, are refused by name; the largest radius and
    /// the default ones are accepted.
    #[test]
    fn spheres_and_shells_outside_the_reach_are_refused() {
        let check = |keys: &str| parse(&format!("{HOLE}{keys}\n")).and_then(|rf| validate(&rf)).map_err(|e| e.to_string());
        for keys in [
            "kind = \"waves\"\nradii = [1.0, 2.4]",
            "kind = \"waves\"",
            "kind = \"waves\"\nl_max = 4\nn_theta = 5",
            "kind = \"psi4\"\nradius = 2.4",
            "kind = \"psi4\"",
            "kind = \"adm\"\nradius = 3.2",
            "kind = \"adm\"",
            "kind = \"constraints\"",
            "kind = \"constraints\"\nr_in = 0.5\nr_out = 0.9",
            "kind = \"constraints\"\nlevel = 1\nr_in = 3.0\nr_out = 9.0",
        ] {
            check(keys).unwrap_or_else(|e| panic!("{keys}: {e}"));
        }
        for (keys, says) in [
            ("kind = \"waves\"\nradii = [1.0, 2.5]", "waves: the sphere of radius 2.5"),
            ("kind = \"waves\"\nradii = [-1.0]", "waves: the sphere of radius -1"),
            ("kind = \"waves\"\nradii = []", "radii is empty"),
            ("kind = \"psi4\"\nradius = 3.5", "psi4: the sphere of radius 3.5"),
            ("kind = \"psi4\"\nradius = 0", "psi4: the sphere of radius 0"),
            ("kind = \"adm\"\nradius = 3.3", "adm: the sphere of radius 3.3"),
            ("kind = \"adm\"\nradius = 40.0", "adm: the sphere of radius 40"),
            ("kind = \"waves\"\nl_max = 4\nn_theta = 4", "waves: n_theta = 4 is too few points: at least 5"),
            ("kind = \"psi4\"\nn_theta = 2", "psi4: n_theta = 2"),
            ("kind = \"adm\"\nn_theta = 0", "adm: n_theta = 0"),
            ("kind = \"constraints\"\nr_in = 2.0\nr_out = 1.0", "no point lies in this shell"),
            ("kind = \"constraints\"\nr_in = 1.5\nr_out = 2.2", "lies outside level 3"),
            ("kind = \"constraints\"\nr_in = 1.0", "give r_out"),
        ] {
            let e = check(keys).expect_err(keys);
            assert!(e.contains("[[observe 1]]") && e.contains(says), "{keys}: {e}");
        }
        // a run file changed in code runs, and its log says it; a sphere outside the grid is refused
        let changed = |r: f64| {
            let mut rf = parse(&format!("{HOLE}kind = \"adm\"\nradius = 3.0\n")).unwrap();
            rf.observe[0].keys.insert("radius".into(), r.into());
            rf
        };
        let rf = changed(3.5);
        validate(&rf).unwrap();
        assert!(super::too_near(&rf)[0].contains("radius 3.5"));
        let mut log = Vec::new();
        let dir = std::env::temp_dir().join(format!("nr_reach_{}", std::process::id()));
        crate::run::runner::run(&rf, "near", &dir, &[], |l| log.push(l.to_string())).unwrap();
        // a shell cut by its box is said too
        let cut = |r: &str| super::cut_shells(&parse(&format!("{HOLE}kind = \"constraints\"\nlevel = 1\nr_out = {r}\n")).unwrap());
        assert!(cut("3.2").is_empty() && cut("3.3")[0].contains("which end at 3.2"), "{:?}", cut("3.3"));
        // and that the shell of two stars lies about the first, on the level of their own boxes
        let stars = |x: f64, level: usize| super::cut_shells(&parse(&format!("format = 4\ndefaults = \"0.16\"\nsystem = \"fluid\"\n[grid]\nspacing = 1.0\npoints = 41\nlevels = 2\n[grid.chains]\nfirst_level = 2\npoints = 21\n[initial_data]\nkind = \"stars\"\n[[initial_data.star]]\nrho_c = 1.28e-3\nposition = [-{x:?}, 0.0, 0.0]\nk = 100.0\n[[initial_data.star]]\nrho_c = 1.28e-3\nposition = [{x:?}, 0.0, 0.0]\nk = 100.0\n[fluid.eos]\nkind = \"gamma_law\"\ngamma = 2.0\n[fluid.atmosphere]\nrho_atm = 1e-10\n[gauge]\neta = 2.0\n[evolution]\nt_end = 1.0\n[evolution.damping]\nkappa1 = 0.02\n[[observe]]\nkind = \"constraints\"\nevery = 1.0\nlevel = {level}\n")).unwrap());
        assert!(stars(10.0, 2).len() == 1 && stars(10.0, 2)[0].contains("star 1's box"), "{:?}", stars(10.0, 2));
        assert!(stars(10.0, 1).is_empty());
        assert!(log.iter().any(|l| l.contains("warning: [[observe 1]] adm: the sphere of radius 3.5")), "{log:?}");
        std::fs::remove_dir_all(&dir).ok();
        assert!(validate(&changed(4.5)).is_err());
    }

    /// A periodic box without cosmology: `constraints` is over every point (its shell held none, and H and M were 0); the
    /// observers of the far field are refused.
    #[test]
    fn a_periodic_box_has_constraints_and_no_far_field() {
        let text = |keys: &str| format!("format = 4\ndefaults = \"0.16\"\nsystem = \"vacuum\"\n[grid]\nspacing = 0.2\npoints = 17\n[boundary]\nkind = \"periodic\"\n[initial_data]\nkind = \"punctures\"\n[[initial_data.puncture]]\nbare_mass = 0.5\nposition = [0.05, 0.05, 0.05]\n[gauge]\ninitial = \"pre_collapsed\"\neta = 2.0\n[evolution]\nt_end = 0.1\n[evolution.damping]\nkappa1 = 0.02\n[[observe]]\nevery = 0.1\n{keys}\n");
        let rf = parse(&text("kind = \"constraints\"")).unwrap();
        let dir = std::env::temp_dir().join(format!("nr_periodic_{}", std::process::id()));
        crate::run::runner::run(&rf, "box", &dir, &[], |_| {}).unwrap();
        let out = crate::run::output::RunOutput::read(&dir.join("box.h5")).unwrap();
        let rows = &out.series("constraints").unwrap().rows;
        let c = build(&rf).unwrap().levels[0][0].grid.periodic_constraints();
        println!("a puncture in a periodic box: {rows:?}");
        assert_eq!(rows[0][1..], [c.hamiltonian_l2, c.momentum_l2]);
        assert!(rows.iter().all(|r| r[1] > 0.0 && r[2].is_finite()));
        std::fs::remove_dir_all(&dir).ok();
        for keys in ["kind = \"adm\"", "kind = \"psi4\"", "kind = \"waves\"", "kind = \"constraints\"\nr_out = 1.0"] {
            let e = parse(&text(keys)).and_then(|rf| validate(&rf)).unwrap_err();
            assert!(e.contains("periodic box"), "{keys}: {e}");
        }
        parse(&text("kind = \"horizon\"\nr0 = 0.4")).and_then(|rf| validate(&rf)).unwrap();
    }

    /// A periodic box lies about `[grid] centre`: its points and the initial data on them are those of the radiative box,
    /// to the last bit (Γ̃ away from the radiative box's outermost two layers, where it takes one-sided differences).
    #[test]
    fn a_periodic_box_lies_about_its_centre() {
        let hole = |keys: &str| format!("system = \"vacuum\"\n[initial_data]\nkind = \"punctures\"\n[[initial_data.puncture]]\nbare_mass = 0.5\nposition = [1.05, -0.35, 0.25]\n{keys}[gauge]\ninitial = \"pre_collapsed\"\neta = 2.0\n");
        let star = "system = \"complex_scalar\"\n[complex_scalar]\npotential = \"mini\"\n[initial_data]\nkind = \"boson_star\"\ndr = 0.002\n[[initial_data.star]]\ncentral_amplitude = 0.07\nposition = [1.2, -0.4, 0.2]\nvelocity = [0.1, 0.0, 0.0]\n[gauge]\neta = 2.0\n".to_string();
        for (name, h, data) in [("puncture", 0.2, hole("")), ("moving puncture", 0.2, hole("momentum = [0.1, 0.0, 0.05]\n")), ("boson star", 0.8, star)] {
            let tree = |b: &str| build(&parse(&format!("format = 4\ndefaults = \"0.16\"\n{data}[grid]\nspacing = {h:?}\npoints = 17\ncentre = [1.0, -0.4, 0.2]\n[boundary]\nkind = \"{b}\"\n[evolution]\nt_end = 1.0\n[evolution.damping]\nkappa1 = 0.02\n")).unwrap()).unwrap();
            let (p, r) = (tree("periodic"), tree("interior_rate"));
            let (p, r) = (&p.levels[0][0], &r.levels[0][0]);
            assert_eq!(p.origin, r.origin);
            assert!((0..17).all(|i| p.grid.coord(i) == r.grid.coord(i)) && p.grid.coord(8) == 0.0);
            let (n, st) = (17, p.grid.raw().len() / 17usize.pow(3));
            let mut compared = 0;
            for (k, (a, b)) in p.grid.raw().iter().zip(r.grid.raw()).enumerate() {
                let (q, f) = (k / st, k % st);
                let inner = [q / (n * n), (q / n) % n, q % n].iter().all(|i| (2..n - 2).contains(i));
                if inner || !(crate::spacetime::z4c::Z_GAM..crate::spacetime::z4c::Z_GAM + 3).contains(&f) {
                    assert_eq!(a.to_bits(), b.to_bits(), "{name}: point {q}, field {f}");
                    compared += 1;
                }
            }
            println!("{name}: {compared} values equal in the periodic and the radiative box");
        }
    }

    /// What is measured on spheres in a periodic box: the horizon, a surface of its own neighbourhood, is that of the
    /// radiative box; the mass and Ψ₄ of a far sphere are not, once the box's images are seen. So `horizon` is allowed and
    /// `adm`, `psi4` and `waves` are refused.
    #[test]
    fn the_horizon_of_a_periodic_box_is_the_holes_and_its_far_field_is_not() {
        use crate::analysis::horizon::{find_horizon, HorizonSettings};
        let rf = |b: &str| parse(&format!("format = 4\ndefaults = \"0.16\"\nsystem = \"vacuum\"\n[grid]\nspacing = 0.125\npoints = 33\n[boundary]\nkind = \"{b}\"\n[initial_data]\nkind = \"punctures\"\n[[initial_data.puncture]]\nbare_mass = 1.0\nposition = [0.0625, 0.0625, 0.0625]\n[gauge]\ninitial = \"pre_collapsed\"\neta = 2.0\n[evolution]\nt_end = 1.0\n[evolution.damping]\nkappa1 = 0.02\n[[observe]]\nkind = \"horizon\"\nevery = 1.0\nr0 = 0.6\n[[observe]]\nkind = \"track\"\nevery = 1.0\n")).unwrap();
        let (mut p, mut r) = (build(&rf("periodic")).unwrap(), build(&rf("interior_rate")).unwrap());
        let params = crate::spacetime::z4c::Z4cParams::default();
        let (dt, rad, start) = (0.03125, 1.25, [0.0625; 3]);
        let (mut xp, mut xr) = (start, start);
        let horizon = |t: &crate::mesh::refinement_tree::RefinedTree| find_horizon(&t.levels[0][0].grid, start, 0.8, &HorizonSettings { tol: 1e-7, ..Default::default() });
        let far = |t: &crate::mesh::refinement_tree::RefinedTree| {
            let g = &t.levels[0][0].grid;
            let s = crate::analysis::sphere::SphereQuadrature::new(rad, 12);
            let psi4 = crate::analysis::psi4::sample_psi4(&g.weyl_fields(), g.metric_fields(), g.n(), g.h(), &s);
            let largest = psi4.iter().map(|v| v[0].hypot(v[1])).fold(0.0, f64::max);
            [g.adm_mass(rad, 16), largest]
        };
        let differ = |a: f64, b: f64| (a / b - 1.0).abs();
        for step in 0..=128 {
            if step % 16 == 0 {
                let (hp, hr, fp, fr) = (horizon(&p), horizon(&r), far(&p), far(&r));
                let m = |h: &Option<crate::analysis::horizon::Horizon>| h.as_ref().map_or(f64::NAN, |h| h.irreducible_mass);
                let apart = (0..3).map(|a| (xp[a] - xr[a]).abs()).fold(0.0, f64::max);
                println!("t = {:.2}: M_irr {:.6} / {:.6}, M_ADM(1.25) {:.4} / {:.4}, max |Psi4| {:.3e} / {:.3e}, tracks {apart:.1e} apart", step as f64 * dt, m(&hp), m(&hr), fp[0], fr[0], fp[1], fr[1]);
                if step == 0 {
                    assert_eq!(m(&hp).to_bits(), m(&hr).to_bits());
                    assert_eq!(fp.map(f64::to_bits), fr.map(f64::to_bits));
                }
                if step <= 32 {
                    assert!(differ(m(&hp), m(&hr)) < 0.01, "{} {}", m(&hp), m(&hr));
                }
                if step == 16 {
                    assert!(apart < 1e-12, "{apart:e}");
                }
                if step == 128 {
                    assert!(differ(fp[0], fr[0]) > 0.1 && differ(fp[1], fr[1]) > 0.1);
                }
            }
            for (t, x) in [(&mut p, &mut xp), (&mut r, &mut xr)] {
                let start = t.shift_at(*x).unwrap();
                t.step(dt, &params, 0.1);
                *x = t.track_from(*x, start, dt).unwrap();
            }
        }
    }

    /// The level of a sphere of Ψ₄: the finest one with six cells to its face (it was three, where Ψ₄ is zero).
    #[test]
    fn a_sphere_is_taken_on_the_finest_level_that_holds_it() {
        let rf = parse(&format!("{HOLE}kind = \"waves\"\n")).unwrap();
        let r = build(&rf).unwrap();
        for (rad, l) in [(0.5, 2), (0.6, 2), (0.61, 1), (0.85, 1), (1.2, 1), (1.21, 0), (1.75, 0), (2.4, 0)] {
            assert_eq!(super::waves_level(&r, rad), l, "radius {rad}");
        }
    }
}
