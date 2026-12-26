// Made by script: the host's flag words, as they stand in gpu/src/lib.rs, and the options of z4c.rs.
fn scheme_code(p: &numerical_relativity::spacetime::z4c::Z4cParams) -> i32 {
    use numerical_relativity::spacetime::z4c::Formulation;
    match p.formulation {
        Formulation::Z4c => 0,
        Formulation::Ccz4 => 1,
        Formulation::Z4cc => 2,
        Formulation::Bssn => 3,
    }
}
fn gauge_flags(p: &numerical_relativity::spacetime::z4c::Z4cParams) -> [i32; 3] {
    use numerical_relativity::spacetime::z4c::{DissipationWeight, DriverCoefficient, Formulation, Lapse, Shift};
    let (evolve_lapse, harmonic) = match p.gauge.lapse {
        Lapse::OnePlusLog => (1, 0),
        Lapse::Harmonic => (1, 1),
        Lapse::Frozen => (0, 0),
    };
    let shift = match p.gauge.shift {
        Shift::Frozen => 0,
        Shift::GammaDriver { coefficient: DriverCoefficient::ThreeQuarters, .. } => 1,
        Shift::Harmonic => 2,
        Shift::GammaDriver { coefficient: DriverCoefficient::One, .. } => 3,
    };
    // (BSSN takes the metric's Γ by its scheme)
    let ricci = p.formulation == Formulation::Z4c && p.ricci_gamma_from_metric();
    let weighted = p.dissipation_weight == DissipationWeight::SqrtChi;
    [evolve_lapse, harmonic + 2 * scheme_code(p) + 8 * i32::from(p.damping.divide_by_lapse) + 16 * i32::from(weighted) + 32 * i32::from(ricci), shift]
}
const FORMULATION: [nr::Formulation; 4] = [nr::Formulation::Z4c, nr::Formulation::Ccz4, nr::Formulation::Z4cc, nr::Formulation::Bssn];
const LAPSE: [nr::Lapse; 3] = [nr::Lapse::OnePlusLog, nr::Lapse::Harmonic, nr::Lapse::Frozen];
const DRIVERCOEFFICIENT: [nr::DriverCoefficient; 2] = [nr::DriverCoefficient::ThreeQuarters, nr::DriverCoefficient::One];
const RICCIGAMMA: [nr::RicciGamma; 2] = [nr::RicciGamma::Evolved, nr::RicciGamma::FromMetric];
const DISSIPATIONWEIGHT: [nr::DissipationWeight; 2] = [nr::DissipationWeight::One, nr::DissipationWeight::SqrtChi];
