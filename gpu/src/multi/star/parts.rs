//! What travels between the blocks of a star: each part of an exchange is a route of its own.

use super::super::here::Here;
use super::super::link::Tag;
use super::super::route::{Mail, Parcel, Post};
use super::super::{Card, LeftOut};
use super::{Block, DEPTHS, FIELD, FLUID, RADIATION, SPECIES};
use crate::device::{CudaView, CudaViewMut};
use roemer_core::spacetime::z4c::{Z4C_FIELDS, Z_ALPHA, Z_BETA, Z_KHAT};

/// What a route carries.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub(super) enum Part {
    /// u and, with a tabulated equation of state, D Y_e, of cells.
    Fluid,
    Electrons,
    /// The spacetime's fields; χ and the conformal metric; the lapse: of points.
    Spacetime,
    Metric,
    Lapse,
    /// The shift.
    Shift,
    /// A_x, A_y, A_z and Φ̃; the vector potential alone; one of the four: of points.
    Field,
    Potential,
    Entry(usize),
    /// The sums of four fine faces.
    FluidFaces,
    ElectronFaces,
    /// Of the neutrinos: the optical depths, the radiation, its χ, of cells; the sums of its fluxes.
    Depths,
    Radiation,
    Chi,
    RadiationFaces,
}

impl Part {
    /// Values per cell, point or face.
    pub fn values(self) -> usize {
        match self {
            Part::Fluid | Part::FluidFaces => FLUID,
            Part::Electrons | Part::ElectronFaces | Part::Lapse | Part::Entry(_) => 1,
            Part::Field => FIELD,
            Part::Potential => FIELD - 1,
            Part::Shift => 3,
            Part::Spacetime => Z4C_FIELDS,
            Part::Metric => Z_KHAT,
            Part::Depths => DEPTHS,
            Part::Radiation | Part::RadiationFaces => RADIATION,
            Part::Chi => SPECIES,
        }
    }

    /// The fluid's conserved quantities in cells.
    pub fn of_cells(self) -> bool {
        matches!(self, Part::Fluid | Part::Electrons)
    }

    /// The neutrinos' values in cells.
    pub fn of_neutrinos(self) -> bool {
        matches!(self, Part::Depths | Part::Radiation | Part::Chi)
    }

    /// Of the quantities in cells and at faces: which entry of [`super::Fluxes`], [`super::Sums`] and [`super::Corrected`] it is.
    pub fn quantity(self) -> Option<usize> {
        match self {
            Part::Fluid | Part::FluidFaces => Some(0),
            Part::Electrons | Part::ElectronFaces => Some(1),
            Part::Radiation | Part::RadiationFaces => Some(2),
            Part::Depths => Some(3),
            Part::Chi => Some(4),
            _ => None,
        }
    }

    /// The magnetic field.
    pub fn of_field(self) -> bool {
        matches!(self, Part::Field | Part::Potential | Part::Entry(_))
    }

    pub fn of_faces(self) -> bool {
        matches!(self, Part::FluidFaces | Part::ElectronFaces | Part::RadiationFaces)
    }

    /// The values of a spacetime (a magnetic field) of so many points that it carries.
    fn fields(self, points: usize) -> std::ops::Range<usize> {
        match self {
            Part::Metric => 0..Z_KHAT * points,
            Part::Lapse => Z_ALPHA * points..(Z_ALPHA + 1) * points,
            Part::Shift => Z_BETA * points..(Z_BETA + 3) * points,
            Part::Entry(k) => k * points..(k + 1) * points,
            _ => 0..self.values() * points,
        }
    }
}

/// Where part `p` of state `k` of `b` lies (of faces: anything; a block without them packs nothing).
pub(super) fn part(p: Part, b: &Block, k: usize) -> CudaView<'_, f64> {
    match p {
        Part::Fluid | Part::FluidFaces => b.u[k].as_view(),
        Part::Electrons | Part::ElectronFaces => b.dye[k].as_view(),
        Part::Depths => b.neutrinos.tau[k].as_view(),
        Part::Radiation | Part::RadiationFaces => b.neutrinos.rad[k].as_view(),
        Part::Chi => b.neutrinos.chi.as_view(),
        p if p.of_field() => b.mag[k].slice(p.fields(b.points())),
        _ => b.z[k].slice(p.fields(b.points())),
    }
}

pub(super) fn part_mut(p: Part, b: &mut Block, k: usize) -> CudaViewMut<'_, f64> {
    let points = b.points();
    match p {
        Part::Fluid | Part::FluidFaces => b.u[k].as_view_mut(),
        Part::Electrons | Part::ElectronFaces => b.dye[k].as_view_mut(),
        Part::Depths => b.neutrinos.tau[k].as_view_mut(),
        Part::Radiation | Part::RadiationFaces => b.neutrinos.rad[k].as_view_mut(),
        Part::Chi => b.neutrinos.chi.as_view_mut(),
        p if p.of_field() => b.mag[k].slice_mut(p.fields(points)),
        _ => b.z[k].slice_mut(p.fields(points)),
    }
}

/// A parcel, and what each of its routes carries.
pub(super) struct Exchange {
    pub parcel: Parcel,
    parts: Vec<Part>,
}

impl Exchange {
    /// `left_out`: the part whose first message is lost (a mistake of the tests).
    pub fn new(routes: Vec<(Part, Post)>, left_out: Option<Part>) -> Self {
        let parts: Vec<Part> = routes.iter().map(|r| r.0).collect();
        let posts = routes.into_iter().map(|(p, post)| if p.quantity().is_some() { post.of_points() } else { post }).collect();
        let parcel = Parcel::new(posts);
        let parcel = match left_out.and_then(|p| parts.iter().position(|q| *q == p)) {
            Some(r) => parcel.without_a_message(r),
            None => parcel,
        };
        Self { parcel, parts }
    }

    /// The routes of the parts that are `wanted`, with those parts.
    pub fn routes(&self, wanted: impl Fn(Part) -> bool) -> Vec<(usize, Part)> {
        self.parts.iter().copied().enumerate().filter(|(_, p)| wanted(*p)).collect()
    }

    /// Pack and send the parts that are `wanted`, which lie side by side; `sources(p)`: part p of every source block.
    pub fn send<'a, I: Iterator<Item = CudaView<'a, f64>>>(&self, cards: &Here<Card>, mail: &mut Mail, wanted: impl Fn(Part) -> bool, sources: impl Fn(Part) -> I, tag: Tag, left_out: LeftOut) -> Result<(), String> {
        let routes = self.routes(wanted);
        let Some(first) = routes.first().map(|r| r.0) else { return Ok(()) };
        self.parcel.send(cards, mail, first..first + routes.len(), |r| sources(self.parts[r]), tag, left_out)
    }
}
