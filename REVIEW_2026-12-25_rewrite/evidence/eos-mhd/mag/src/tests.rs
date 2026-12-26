use numerical_relativity::hydro::fluid_tree::mhd_tests as t;
use numerical_relativity::hydro::mhd::tests as m;
/// The project's own tests of the magnetised fluid, run on this copy with the wrong version `a[0]` (0: as it is); `a[1..]`: names (default: all).
pub fn run(a: &[String]) {
    numerical_relativity::hydro::mhd::MUT.store(a[0].parse().unwrap(), std::sync::atomic::Ordering::Relaxed);
    macro_rules! l { ($($p:ident :: $n:ident),*) => { vec![$((stringify!($n), $p::$n as fn())),*] } }
    use m::oblique as o;
    let all = l!(m::zero_field_is_the_hydrodynamics_bit_for_bit, m::the_magnetised_recovery_inverts_the_conserved_variables, m::the_cold_recovery_keeps_d_and_s, m::alfven_wave_converges_at_second_order,
        m::brio_wu_shock_tube_against_the_exact_solution, m::field_loop_keeps_div_b_at_round_off, m::the_magnetised_physics_with_an_ideal_gas_table_is_the_gamma_laws, m::igm_limits_cap_w_and_bound_the_pressure,
        m::a_superluminal_cell_leaves_the_fluxes_and_the_field_finite, o::oblique_alfven_wave_converges_at_second_order, t::a_magnetised_blob_crosses_a_refined_box, t::a_zero_field_is_the_hydrodynamics_bit_for_bit,
        t::a_magnetised_tov_star_stays_in_equilibrium, t::a_magnetised_star_from_an_ideal_gas_table_is_the_gamma_law_star, t::d_ye_with_the_field_is_conserved_on_refined_levels,
        t::the_magnetic_prolongation_is_third_order_and_the_extrapolation_linear, t::a_magnetised_hot_star_with_m1_neutrinos, t::m1_exchange_leaves_the_magnetic_energy_alone, t::leakage_cooling_leaves_the_magnetic_energy_alone,
        t::a_failed_magnetised_recovery_in_a_covered_cell_is_reset_not_fatal, t::a_failed_magnetised_recovery_in_the_strong_field_is_reset_not_fatal, t::the_magnetised_recovery_after_the_neutrino_exchange_fails_no_more_often);
    std::panic::set_hook(Box::new(|_| {}));
    for (n, f) in all {
        if a.len() > 1 && !a[1..].iter().any(|x| n.contains(x.as_str())) { continue; }
        let t0 = std::time::Instant::now();
        let ok = std::panic::catch_unwind(f).is_ok();
        eprintln!("wrong version {}: {} {n} {:.1} s", a[0], if ok { "ok    " } else { "FAILED" }, t0.elapsed().as_secs_f64());
    }
}
