"""GR-Athena++'s input files for the runs of ../PLAN.md: inputs.py FOLDER writes FOLDER/<run>/t.inp (needs ../../star-at-rest/tools/inputs.py)."""
import importlib.util, os, sys
here = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("one_level", os.path.join(here, "../../star-at-rest/tools/inputs.py"))
one = importlib.util.module_from_spec(spec)
argv, sys.argv = sys.argv, ["", os.path.join(sys.argv[1], "one_level_unused")]      # that script writes its own files when loaded
spec.loader.exec_module(one); sys.argv = argv
T_END = 50
for h in (1.0, 0.75, 0.5, 0.375):
    EDGE, FINE = (32, 16) if h == 1 else (24, 12)      # the code needs blocks of 8 cells or more
    root = round(EDGE / h)                    # cells of the coarse level on a side, in 4 x 4 x 4 blocks
    for name, matched, scheme in (("mc", True, "mc"), ("wenoz", True, "wenoz"), ("own", False, "wenoz")):
        s = one.text(EDGE, root, root // 4, matched, scheme, False, T_END, T_END)
        assert s.count("refinement = none") == 1
        s = s.replace("refinement = none", "refinement = static\nnumlevel = 2")
        s = s[:s.index("<output1>")] + f"""<refinement1>
level = 1
{"".join(f"x{a}min = {-FINE + 0.01}{chr(10)}x{a}max = {FINE - 0.01}{chr(10)}" for a in (1, 2, 3))}<output1>
file_type = hst
dt = 0.75
data_format = %.16e
<output2>
file_type = hdf5
variable = hydro.prim
x3_slice = 0.1
dt = 0.75
<output3>
file_type = hdf5
variable = hydro.prim
dt = 25
<output4>
file_type = hdf5
variable = geom.z4c
dt = 25
"""
        d = os.path.join(sys.argv[1], f"{name}_{h:g}"); os.makedirs(d, exist_ok=True)
        open(os.path.join(d, "t.inp"), "w").write(s)
