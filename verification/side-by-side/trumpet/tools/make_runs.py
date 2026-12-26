"""Parameter files of the plan's runs in the Einstein Toolkit: make_runs.py FOLDER   (from trial.par; ../PLAN.md, sections 7 and 8)
For each spacing first write_<levels>.par, which writes the grid with flat space; fill.py puts the slice into it; then the runs."""
import os, re, sys

here = os.path.dirname(os.path.abspath(__file__))
base = open(os.path.join(here, "trial.par")).read()


def put(s, key, value):
    s, n = re.subn(rf"(?m)^{re.escape(key)}\s*=.*$", f"{key} = {value}", s)
    return s if n else s + f"{key} = {value}\n"


def make(levels, order, equal, write=False):
    s = base
    for a in "xyz":
        s = put(put(put(s, f"CoordBase::{a}min", -192), f"CoordBase::{a}max", 192), f"CoordBase::d{a}", 6.0)
    s = put(s, "Carpet::max_refinement_levels", levels)
    s = put(s, "Carpet::prolongation_order_space", order)
    s = re.sub(r"(?m)^CarpetRegrid2::(num_levels_1|radius_1).*\n", "", s) + f"CarpetRegrid2::num_levels_1 = {levels}\n"
    for l in range(1, levels):
        s += f"CarpetRegrid2::radius_1[{l}] = {29 * 6 / 2**l}\n"      # 29 points: where Roemer's box of 32 begins to be filled from outside
    s = put(s, "ML_BSSN::epsDiss", 0.1)
    fine = 2 ** (levels - 1)      # steps of the finest level to one of the coarsest, 1.5M
    if equal:
        s += 'Carpet::time_refinement_factors = "[' + ",".join("1" * levels) + ']"\n'
        s = put(s, "Time::dtfac", 0.25 / fine)
    if write:
        s = put(s, "Cactus::cctk_itlast", 0)
        return re.sub(r"(?m)^IO::filereader.*\n", "", s)
    s = re.sub(r"(?m)^IOHDF5::.*\n", "", s)
    s = put(s, "Cactus::cctk_itlast", 14 * fine)
    s = put(s, "IO::filereader_ID_files", f'"given_{levels}"')
    s += f'IOASCII::out1D_every = {fine}\nIOASCII::out1D_vars = "ADMBase::metric ADMBase::lapse"\nIOASCII::out1D_y = no\nIOASCII::out1D_z = no\nIOASCII::out1D_d = no\n'
    s += "IOASCII::out1D_xline_y = 0\nIOASCII::out1D_xline_z = 0\n"
    return s + f'IOBasic::outInfo_every = {fine}\nIOBasic::outInfo_vars = "Carpet::physical_time_per_hour ADMBase::alp"\n'


if __name__ == "__main__":
    for name, text in {"write_7": make(7, 5, False, True), "write_8": make(8, 5, False, True), "T1c": make(7, 3, False), "T1": make(7, 5, False), "T3": make(7, 5, True), "T2c": make(8, 3, False), "T2": make(8, 5, False)}.items():
        open(os.path.join(sys.argv[1], name + ".par"), "w").write(text)
