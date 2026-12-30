"""Parameter files of the plan's runs in the Einstein Toolkit: make_runs.py FOLDER   (../PLAN.md, sections 3 and 7)
write_NAME.par writes the grid with empty space, fill.py puts the star into it, NAME.par is the run.
The boxes: Roemer's coarsest level and its first two boxes; its two finest boxes follow the star, here they stand still and cover its whole path. Their edges lie on the points of the next coarser level on all three grids."""
import os, sys

BOXES = {1: (96.0, 96.0, 96.0), 2: (57.6, 57.6, 48.0), 3: (43.2, 38.4, 24.0), 4: (28.8, 24.0, 12.0)}      # half-widths in x, y, z
GRIDS = {"low": 6.4, "medium": 4.8, "high": 3.84}                                                        # spacing of the coarsest level; the finest is 1/16 of it
OUTER, EVERY, END = 192.0, 4.8, 384.0
THORNS = """ADMBase ADMCoupling ADMMacros AEILocalInterp Boundary CartGrid3D CoordBase CoordGauge Constants Fortran GenericFD InitBase IOUtil LocalInterp
LocalReduce LoopControl ML_ADMConstraints {code} {code}_Helper MoL NewRad SpaceMask SphericalSurface StaticConformal SymBase Time TmunuBase Carpet CarpetInterp
CarpetIOBasic CarpetIOScalar CarpetIOASCII CarpetIOHDF5 CarpetLib CarpetReduce CarpetRegrid2 CarpetSlab Slab Vectors Dissipation ReflectionSymmetry
ScalarBase ScalarEvolve ScalarInit"""


def make(name, h0, end=None, code="ML_CCZ4"):
    fine = 16; p = []; put = lambda k, v: p.append(f"{k} = {v}")
    put("ActiveThorns", '"' + THORNS.format(code=code) + '"')
    put("CoordBase::domainsize", '"minmax"')
    for a in "xyz":
        put(f"CoordBase::{a}min", 0 if a == "z" else -OUTER); put(f"CoordBase::{a}max", OUTER); put(f"CoordBase::d{a}", h0)
        for side in ("lower", "upper"): put(f"CoordBase::boundary_size_{a}_{side}", 3); put(f"CoordBase::boundary_shiftout_{a}_{side}", 1)
    for k, v in (("CartGrid3D::type", '"coordbase"'), ("ReflectionSymmetry::reflection_z", "yes"), ("ReflectionSymmetry::avoid_origin_z", "no"), ("Carpet::domain_from_coordbase", "yes"), ("Carpet::max_refinement_levels", 5), ("driver::ghost_size", 3),
                 ("Carpet::use_buffer_zones", "yes"), ("Carpet::prolongation_order_space", 5), ("Carpet::prolongation_order_time", 2), ("Carpet::init_fill_timelevels", "yes"), ("InitBase::initial_data_setup_method", '"init_all_levels"'),
                 ("CarpetRegrid2::num_centres", 1), ("CarpetRegrid2::num_levels_1", 5)): put(k, v)
    for l, b in BOXES.items():
        for a, w in zip("xyz", b): put(f"CarpetRegrid2::radius_{a}_1[{l}]", w)
    for k, v in (("MoL::ODE_Method", '"RK4"'), ("MoL::MoL_Intermediate_Steps", 4), ("MoL::MoL_Num_Scratch_Levels", 1), ("Time::dtfac", 0.25), ("ADMBase::metric_type", '"physical"')): put(k, v)
    for q in ("metric", "lapse", "shift"): put(f"ADMBase::{q}_timelevels", 3)
    for q in ("", "lapse_", "shift_", "dtlapse_", "dtshift_"): put(f"ADMBase::{q}evolution_method", f'"{code}"')
    for k, v in (("initial_boundary_condition", '"extrapolate-gammas"'), ("rhs_boundary_condition", '"NewRad"'), ("tile_size", -1), ("harmonicN", 1), ("harmonicF", 2.0), ("evolveA", 0), ("evolveB", 0), ("shiftGammaCoeff", 0.75),
                 ("betaDriver", 0.933333333333333), ("fdOrder", 4), ("epsDiss", 0.1), *((("dampk1", 0.1), ("dampk2", 0.0)) if code == "ML_CCZ4" else ())): put(f"{code}::{k}", v)
    for k, v in (("TmunuBase::stress_energy_storage", "yes"), ("TmunuBase::stress_energy_at_RHS", "yes"), ("TmunuBase::timelevels", 1), ("TmunuBase::prolongation_type", '"none"'), ("ScalarBase::evolution_method", '"ScalarEvolve"'), ("ScalarBase::mu", 1.0), ("ScalarBase::V_lambda", 0.0),
                 ("ScalarBase::initial_scalar", '"none"' if end is not None else '"ID_SF_Const"'), ("ScalarInit::ampSF", 0.0), ("Dissipation::order", 5), ("Dissipation::epsdis", 0.1), ("Dissipation::vars", '"ScalarBase::phi ScalarBase::Kphi"')): put(k, v)
    put("IO::out_dir", "$parfile"); put("IOHDF5::one_file_per_group", "no")
    put("Cactus::terminate", '"iteration"')
    start = "ADMBase::metric ADMBase::curv ADMBase::lapse ADMBase::shift ScalarBase::phi ScalarBase::Kphi"
    if end is None:
        put("Cactus::cctk_itlast", 0); put("IOHDF5::out_every", 1); put("IOHDF5::out_vars", f'"{start}"'); return "\n".join(p) + "\n"
    dt = h0 / 4 / fine; every = round(EVERY / dt); assert abs(every * dt - EVERY) < 1e-9
    put("Cactus::cctk_itlast", round(end / dt) if end >= 1 else 4)
    if end < 1: every = 1
    for k, v in (("IO::filereader_ID_dir", '"."'), ("IO::filereader_ID_files", f'"given_{name}"'), ("IO::filereader_ID_vars", f'"{start}"'), ("IOHDF5::out_every", every), ("IOHDF5::out_vars", '"ADMBase::metric ScalarBase::phi ScalarBase::Kphi"'),
                 ("IOScalar::outScalar_every", every), ("IOScalar::outScalar_reductions", '"minimum maximum norm2"'), ("IOScalar::outScalar_vars", '"ML_ADMConstraints::H ADMBase::alp ADMBase::gxx"'), ("IOBasic::outInfo_every", fine), ("IOBasic::outInfo_vars", '"Carpet::physical_time_per_hour ADMBase::alp"'),
                 ("IO::checkpoint_dir", "$parfile"), ("IO::recover_dir", "$parfile"), ("IO::recover", '"autoprobe"'), ("IO::checkpoint_ID", "no"), ("IO::checkpoint_every_walltime_hours", 1), ("IO::checkpoint_keep", 1), ("IOHDF5::checkpoint", "yes")): put(k, v)
    return "\n".join(p) + "\n"


def runs():
    out = {}
    for n, h in GRIDS.items(): out[f"write_{n}"] = make(n, h); out[n] = make(n, h, END)
    out["trial"] = make("low", 6.4, 0.5)                        # four of the finest steps
    out["write_rest"] = make("rest", 6.4); out["rest"] = make("rest", 6.4, 48.0)
    out["usual"] = make("low", 6.4, END, code="ML_BSSN")        # the Toolkit's usual equations
    return out


if __name__ == "__main__":
    for n, t in runs().items(): open(os.path.join(sys.argv[1], n + ".par"), "w").write(t)
