// (the names of solver/src/spacetime/z4c.rs that the physics uses, so that this crate builds alone)
pub const SYM6: [(usize, usize); 6] = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)];
pub const fn sym6(i: usize, j: usize) -> usize { let (a, b) = if i <= j { (i, j) } else { (j, i) }; match (a, b) { (0, 0) => 0, (0, 1) => 1, (0, 2) => 2, (1, 1) => 3, (1, 2) => 4, _ => 5 } }
pub const Z4C_FIELDS: usize = 22;
pub const Z_CHI: usize = 0; pub const Z_GT: usize = 1; pub const Z_KHAT: usize = 7; pub const Z_AT: usize = 8; pub const Z_THETA: usize = 14; pub const Z_GAM: usize = 15; pub const Z_ALPHA: usize = 18; pub const Z_BETA: usize = 19;
#[derive(Clone, Copy, PartialEq, Eq)] pub enum Formulation { Z4c, Ccz4, Z4cc, Bssn }
#[derive(Clone, Copy, PartialEq, Eq)] pub enum Lapse { OnePlusLog, Harmonic, Frozen }
#[derive(Clone, Copy, PartialEq, Eq)] pub enum DriverCoefficient { ThreeQuarters, One }
