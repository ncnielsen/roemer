//! The hot star of `leakage_with_a_real_table`, written out quantity by quantity in the order in which they are computed.
//! `run.sh` puts this file into a worktree of any version since 6cbeb206 and adapts the few names that have moved.
//! NR_EOS_TABLE: the table; DUMP: the folder of the results. One file per quantity: `NAME.f64`, little-endian numbers.
use super::*;
use crate::hydro::eos::ln;
use crate::hydro::fluid_tree::FluidTree;
use crate::mesh::refinement_tree::RefinedTree;
use crate::spacetime::z4c::Z4cParams;
use crate::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};

fn put(name: &str, v: impl IntoIterator<Item = f64>) {
    let b: Vec<u8> = v.into_iter().flat_map(|x| x.to_le_bytes()).collect();
    std::fs::write(std::path::Path::new(&std::env::var("DUMP").unwrap()).join(format!("{name}.f64")), b).unwrap();
}

/// A quantity of every cell of every level (levels one after another).
fn cells<const N: usize>(ft: &FluidTree, name: &str, f: impl Fn(&CellFluid, usize) -> [f64; N]) {
    put(name, ft.fluids.iter().flatten().flat_map(|b| (0..b.u.len()).flat_map(|p| f(b, p)).collect::<Vec<_>>()).collect::<Vec<_>>());
}

fn state(ft: &FluidTree, tag: &str) {
    cells(ft, &format!("{tag}_prim"), |b, p| b.q[p]);
    cells(ft, &format!("{tag}_cons"), |b, p| b.u[p]);
    cells(ft, &format!("{tag}_ye"), |b, p| [b.ye[p]]);
    cells(ft, &format!("{tag}_lnT"), |b, p| [b.temp[p]]);
    cells(ft, &format!("{tag}_metric"), |b, p| {
        let (m, g) = (&b.metric[p], b.metric[p].g);
        [m.alpha, m.sqrtg, g[0], g[1], g[2], g[3], g[4], g[5]]
    });
}

#[test]
#[ignore = "needs a table: NR_EOS_TABLE, DUMP"]
fn dump_the_hot_star() {
    let path = std::env::var("NR_EOS_TABLE").unwrap();
    let t = crate::hydro::eos::tabulated::load(std::path::Path::new(&path), 0.01).unwrap();
    let eos = Eos::Tabulated(crate::hydro::eos::Tabulated::new(t, 0.01, -1.0));
    // 1. the table at fixed states between its nodes, and its cold slice
    let (mut st, mut thermo, mut comp) = (vec![], vec![], vec![]);
    for i in 0..45 {
        for j in 0..20 {
            for k in 0..9 {
                let (rho, y, ye) = (10f64.powf(4.0 + 0.25 * i as f64) / DENSITY_UNIT_CGS, ln(0.02 * 1.55f64.powi(j)), 0.04 + 0.055 * k as f64);
                st.extend([rho, y, ye]);
                thermo.extend([t.pressure_at(rho, y, ye), t.eps_at(rho, y, ye)]);
                comp.extend(t.composition_at(rho, y, ye));
            }
        }
    }
    put("a1_states", st);
    put("a2_thermo", thermo);
    put("a3_composition", comp);
    let rhos: Vec<f64> = (0..1150).map(|i| 10f64.powf(4.0 + 0.01 * i as f64) / DENSITY_UNIT_CGS).collect();
    put("a4_cold_ye", rhos.iter().map(|&r| t.cold_ye(r)));
    put("a5_cold_p_eps", rhos.iter().flat_map(|&r| [t.cold_pressure(r), t.cold_eps(r)]));
    put("a6_shift", [t.shift()]);
    // 2. the star
    let tov = crate::hydro::fluid3d::Tov::solve_eos(&eos, 0.0, 8e14 / DENSITY_UNIT_CGS);
    put("b1_tov_mass_radius", [tov.mass, tov.radius, tov.radius_isotropic, tov.rest_mass]);
    put(
        "b2_tov_profile",
        (0..2000).flat_map(|i| {
            let r = i as f64 * 0.01;
            let (m, q) = tov.at([r, 0.0, 0.0]);
            [r, q[0], q[4], m.0[0], m.2]
        }),
    );
    let lk = Leakage::default();
    let p = lk.params();
    put("c0_constants", p[..25].iter().copied());
    for levels in [1, 2] {
        let g = |s: &str| format!("g{levels}_{s}");
        let boxes = if levels == 1 { vec![vec![(41, 0.6, [0.0; 3])]] } else { vec![vec![(41, 0.6, [0.0; 3])], vec![(41, 0.3, [0.0; 3])]] };
        let mut tree = RefinedTree::new(boxes.iter().map(|lv| lv.iter().map(|&(n, h, o)| (Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld), o)).collect()).collect()).unwrap();
        tree.fill_from_adm(|x| tov.at(x).0);
        let mut ft = FluidTree::new(tree, crate::hydro::fluid_options::FluidOptions::new(eos, 1e-10), |x| tov.at(x).1, Z4cParams::default(), 0.1, true).unwrap();
        // 3. the state on the grid: as set up, and heated with the cold slice's Y_e
        cells(&ft, &g("d0_where"), |b, p| {
            let x = b.centre_of(p);
            [x[0], x[1], x[2], b.h]
        });
        state(&ft, &g("d1_cold"));
        for f in ft.fluids.iter_mut().flatten() {
            for q in 0..f.u.len() {
                if f.q[q][0] > 1e10 / DENSITY_UNIT_CGS {
                    f.temp[q] = ln(10.0);
                }
            }
        }
        ft.set_ye_with(|_, rho, _| t.cold_ye(rho)).unwrap();
        state(&ft, &g("d2_hot"));
        cells(&ft, &g("d3_composition"), |b, p| t.composition_at(b.q[p][0], b.temp[p], b.ye[p]));
        // 4. opacities and free rates of the transparent gas
        let zero = [0.0; NTAU];
        let at = |b: &CellFluid, q: usize, tau: &[f64; NTAU]| {
            let c = t.composition_at(b.q[q][0], b.temp[q], b.ye[q]);
            cell_rates(&p, b.q[q][0], b.temp[q], b.ye[q], &c, tau, false)
        };
        cells(&ft, &g("e1_kappa_free"), |b, q| at(b, q, &zero).kappa);
        cells(&ft, &g("e2_rates_free"), |b, q| {
            let r = at(b, q, &zero);
            [r.r_free[0], r.r_free[1], r.r_free[2], r.q_free[0], r.q_free[1], r.q_free[2]]
        });
        // 5. the optical depths
        let (its, change) = ft.enable_leakage(lk).unwrap();
        put(&g("f1_sweeps"), [its as f64, change]);
        cells(&ft, &g("f2_tau"), |b, q| b.tau[q]);
        // 6. opacities, free and effective rates at these depths
        cells(&ft, &g("h1_kappa"), |b, q| at(b, q, &b.tau[q]).kappa);
        cells(&ft, &g("h2_rates_free"), |b, q| {
            let r = at(b, q, &b.tau[q]);
            [r.r_free[0], r.r_free[1], r.r_free[2], r.q_free[0], r.q_free[1], r.q_free[2]]
        });
        cells(&ft, &g("h3_rates_effective"), |b, q| {
            let r = at(b, q, &b.tau[q]);
            [r.r_eff[0], r.r_eff[1], r.r_eff[2], r.q_eff[0], r.q_eff[1], r.q_eff[2]]
        });
        // 7. with the lapse, the volume and the atmosphere left out; what the sum over the levels counts
        put(&g("i1_emission"), ft.fluids.iter().flatten().flat_map(|b| emission(b, &p).into_iter().flatten().collect::<Vec<_>>()).collect::<Vec<_>>());
        let counted = std::cell::RefCell::new(ft.fluids.iter().map(|l| vec![0.0; l[0].u.len()]).collect::<Vec<_>>());
        ft.composite_sum_at(|l, _, q, vol| {
            counted.borrow_mut()[l][q] = vol;
            0.0
        });
        put(&g("i2_volume_counted"), counted.into_inner().into_iter().flatten());
        // 8. the sum
        put(&g("j1_luminosities"), ft.luminosities(false));
    }
}
