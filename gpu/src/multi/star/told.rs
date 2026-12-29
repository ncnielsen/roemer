//! What a star's kernels take of the run, in numbers: all that the second computer of a run needs to know of the matter, beside the
//! table of a tabulated equation of state, which follows ([`super::super::pair::invite`]).

use super::super::pair::{Reader, Writer};
use super::super::{stage, LeftOut, Number};
use crate::fluid_tree::VMSZ;
use super::{memory::Physics, DEPTHS, FIELD, FLUID, RADIATION, SPECIES};
use roemer_core::hydro::fluid_cells::{Coupling, Kept, Prolongation};
use roemer_core::hydro::fluid_tree::FluidTree;
use roemer_core::hydro::m1::ClosureKind;
use roemer_core::hydro::mhd::{MhdParams, OuterPotential};
use roemer_core::run::residency::FluidPhysics;

/// What every block needs to know of the run.
#[derive(Clone, Debug, PartialEq)]
pub(in super::super) struct Problem {
    pub(super) ghost: usize,
    pub(super) gamma: f64,
    /// The coefficients of the equation of state (`Eos::table`); it is a table, of its own.
    pub(super) coefficients: Vec<f64>,
    pub(super) table: bool,
    /// Reconstruction, Riemann solver, positivity, as [`crate::fluid_tree::GpuFluidTree`]'s `scheme`.
    pub(super) scheme: (i32, i32, i32),
    /// How the points and the cells are coupled.
    pub(super) coupling: Coupling,
    /// `fc_ghosts`' mode.
    pub(super) prolongation: i32,
    /// The magnetic field's treatment, if there is a field.
    pub(super) field: Option<MhdParams>,
    /// The leakage's sweeps per step; whether the M1 transport has Eddington's closure; the constants of either.
    pub(super) leakage: Option<usize>,
    pub(super) m1: Option<bool>,
    pub(super) constants: Vec<f64>,
    pub(super) equations: stage::Equations,
    pub(super) newrad: bool,
    /// The spacetime does not evolve (Cowling).
    pub(super) fixed: bool,
    pub(super) reflux: bool,
    pub(super) rho_atm: f64,
    pub(super) atm: [f64; 9],
    pub(super) strong_sqrt_gamma: f64,
}

const OUTER: [OuterPotential; 3] = [OuterPotential::Extrapolate, OuterPotential::Gradient, OuterPotential::Fixed];

impl Problem {
    pub fn of(ft: &FluidTree) -> Self {
        let (f, grid) = (&ft.fluids[0][0], &ft.tree.levels[0][0].grid);
        Self {
            ghost: f.ghost(),
            gamma: f.eos.gamma_arg(),
            coefficients: f.eos.table().to_vec(),
            table: f.eos.is_tabulated(),
            scheme: (f.scheme.reconstruction.code(), f.scheme.riemann.code(), f.scheme.positivity as i32),
            coupling: f.coupling,
            prolongation: (f.prolongation == Prolongation::Mc) as i32,
            field: f.mhd,
            leakage: ft.leakage.as_ref().map(|(leakage, _)| leakage.sweeps),
            m1: ft.m1.as_ref().map(|(m1, _)| m1.closure == ClosureKind::Eddington),
            constants: ft.m1.as_ref().map(|(_, constants)| constants.clone()).or(ft.leakage.as_ref().map(|(_, constants)| constants.to_vec())).unwrap_or_default(),
            equations: stage::Equations::new(&ft.params, ft.eps_ko),
            newrad: grid.radpower().is_some(),
            fixed: ft.cowling,
            reflux: ft.reflux,
            rho_atm: f.rho_atm,
            atm: f.atm.gpu_params(),
            strong_sqrt_gamma: f.strong_sqrt_gamma,
        }
    }

    /// What the second computer is told: this, but for the mistakes of the tests.
    pub(super) fn told_with(&self, left_out: LeftOut) -> Self {
        let mut told = self.clone();
        match left_out {
            LeftOut::Told(Number::Gamma) => told.gamma *= 1.0 + 1e-9,
            LeftOut::Told(Number::Xi) => told.field.iter_mut().for_each(|m| m.xi *= 1.01),
            LeftOut::Told(Number::Rates) => told.constants.iter_mut().for_each(|v| *v *= 1.0 + 1e-9),
            _ => {}
        }
        told
    }

    /// All but the equations, which every invitation has.
    pub fn write(&self, w: &mut Writer) {
        let whether = |w: &mut Writer, v: bool| _ = w.int(v as usize);
        let numbers = |w: &mut Writer, v: &[f64]| _ = w.list(v, |w, v| _ = w.real(*v));
        w.int(self.ghost).real(self.gamma);
        numbers(w, &self.coefficients);
        whether(w, self.table);
        w.int(self.scheme.0 as usize).int(self.scheme.1 as usize).int(self.scheme.2 as usize);
        whether(w, self.coupling == Coupling::FourthOrder);
        w.int(self.prolongation as usize);
        w.list(self.field.as_slice(), |w, m| {
            w.real(m.xi).real(m.w_max).int(m.p_limits as usize).real(m.k_cold).int(OUTER.iter().position(|o| *o == m.outer).expect("every boundary is in its list"));
        });
        w.list(self.leakage.as_slice(), |w, sweeps| _ = w.int(*sweeps)).list(self.m1.as_slice(), |w, e| _ = w.int(*e as usize));
        numbers(w, &self.constants);
        [self.newrad, self.fixed, self.reflux].into_iter().for_each(|v| whether(w, v));
        w.real(self.rho_atm);
        numbers(w, &self.atm);
        w.real(self.strong_sqrt_gamma);
    }

    pub fn read(r: &mut Reader, equations: stage::Equations) -> Result<Self, String> {
        fn whether(r: &mut Reader) -> Result<bool, String> {
            Ok(r.int()? != 0)
        }
        fn numbers(r: &mut Reader) -> Result<Vec<f64>, String> {
            r.list(|r| r.real())
        }
        let field = |r: &mut Reader| {
            let (xi, w_max, p_limits, k_cold) = (r.real()?, r.real()?, whether(r)?, r.real()?);
            Ok(MhdParams { xi, w_max, p_limits, k_cold, outer: *OUTER.get(r.int()?).ok_or("an unknown outer boundary of the magnetic field")? })
        };
        Ok(Self {
            ghost: r.int()?,
            gamma: r.real()?,
            coefficients: numbers(r)?,
            table: whether(r)?,
            scheme: (r.int()? as i32, r.int()? as i32, r.int()? as i32),
            coupling: if whether(r)? { Coupling::FourthOrder } else { Coupling::Mean },
            prolongation: r.int()? as i32,
            field: r.list(field)?.pop(),
            leakage: r.list(|r| r.int())?.pop(),
            m1: r.list(whether)?.pop(),
            constants: numbers(r)?,
            equations,
            newrad: whether(r)?,
            fixed: whether(r)?,
            reflux: whether(r)?,
            rho_atm: r.real()?,
            atm: numbers(r)?.try_into().map_err(|_| "an atmosphere of another kind")?,
            strong_sqrt_gamma: r.real()?,
        })
    }

    /// The table as the kernels take it.
    pub(super) fn tab(&self) -> i32 {
        self.table as i32
    }

    /// Values of an array of D Y_e, Y_e or ln T that would have `cells`.
    pub(super) fn ye(&self, cells: usize) -> usize {
        if self.table { cells } else { 1 }
    }

    /// The arrays of the fluid's state in this run.
    pub(super) fn kept(&self) -> Vec<Kept> {
        FluidPhysics { mhd: self.field.is_some(), table: self.table, leakage: self.leakage.is_some(), m1: self.m1.is_some(), ..Default::default() }.kept()
    }

    pub fn neutrinos(&self) -> bool {
        self.leakage.is_some() || self.m1.is_some()
    }

    pub fn magnetised(&self) -> bool {
        self.field.is_some()
    }

    /// Whether the equation of state's table follows the invitation.
    pub fn tabulated(&self) -> bool {
        self.table
    }

    pub fn equations(&self) -> stage::Equations {
        self.equations
    }

    /// Values of the leakage's and of M1's arrays that would have `len`.
    pub(super) fn with_depths(&self, len: usize) -> usize {
        if self.leakage.is_some() { len } else { 1 }
    }

    pub(super) fn with_radiation(&self, len: usize) -> usize {
        if self.m1.is_some() { len } else { 1 }
    }

    /// Values of each of the quantities ([`super::QUANTITIES`]) in `count` cells or faces.
    pub(super) fn quantities(&self, count: usize) -> [usize; super::QUANTITIES] {
        [FLUID * count, self.ye(count), self.with_radiation(RADIATION * count), self.with_depths(DEPTHS * count), self.with_radiation(SPECIES * count)]
    }

    pub fn coupling(&self) -> Coupling {
        self.coupling
    }

    /// Values of the metric at so many points: for the magnetic field, and for the faces with [`Coupling::FourthOrder`].
    pub(super) fn at_points(&self, points: usize) -> usize {
        if self.field.is_some() || self.coupling == Coupling::FourthOrder { VMSZ * points } else { 1 }
    }

    /// Values of an array of the magnetic field that would have `len`.
    pub(super) fn with_field(&self, len: usize) -> usize {
        if self.field.is_some() { len } else { 1 }
    }

    /// Values that a block with these stored points and cells has of an array of the state.
    pub(super) fn values(&self, k: Kept, points: usize, cells: usize) -> usize {
        // (a box of 2 points per side has one cell)
        if k == Kept::Mag { FIELD * points } else { k.values(2) * cells }
    }

    /// What the memory of a run depends on; `table`: the values of the table that is not on the cards yet.
    pub(super) fn physics(&self, table: Option<usize>) -> Physics {
        Physics { ghost: self.ghost, table: self.table.then_some(table.unwrap_or(0)), fixed: self.fixed, field: self.field.is_some(), leakage: self.leakage.is_some(), m1: self.m1.is_some(), coupling: self.coupling, reflux: self.reflux, newrad: self.newrad }
    }
}
