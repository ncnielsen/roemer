"""GR-Athena++'s input files for ../PLAN.md: inputs.py FOLDER writes FOLDER/<run>/t.inp (settings from ../../star-at-rest/tools/inputs.py)."""
import importlib.util, os, sys, tempfile
HERE = os.path.dirname(os.path.abspath(__file__))
# run: points a side, points a block, matched?, scheme, end, time between slices
RUNS = {"m0375": (128, 32, True, "mc", 1000, 0.75), "o05": (96, 24, False, "wenoz", 1000, 1.0), "o0375": (128, 32, False, "wenoz", 1000, 0.75),
        "m025": (192, 32, True, "mc", 20, 0.5), "o025": (192, 32, False, "wenoz", 20, 0.5)}


def settings():
    """The function text() of the first comparison; that script writes its own files when loaded, here into a folder that is thrown away."""
    s = importlib.util.spec_from_file_location("one_level", os.path.join(HERE, "../../star-at-rest/tools/inputs.py")); m = importlib.util.module_from_spec(s)
    with tempfile.TemporaryDirectory() as d:
        argv, sys.argv = sys.argv, ["", d]; s.loader.exec_module(m); sys.argv = argv
    return m.text


def outputs(slices, fields, restart):
    slab = "".join(f"<output{i}>\nfile_type = hdf5\nvariable = {v}\nx3_slice = 0.1\ndt = {slices}\n" for i, v in ((2, "hydro.prim"), (3, "geom.z4c")))
    full = "".join(f"<output{i}>\nfile_type = hdf5\nvariable = {v}\ndt = {fields}\n" for i, v in ((4, "hydro.prim"), (5, "geom.z4c")))
    return f"<output1>\nfile_type = hst\ndt = {slices}\ndata_format = %.16e\n{slab}{full}<output6>\nfile_type = rst\ndt = {restart}\n"


if __name__ == "__main__":
    text = settings()
    for run, (n, block, matched, scheme, end, every) in RUNS.items():
        s = text(24, n, block, matched, scheme, False, end, every)
        d = os.path.join(sys.argv[1], run); os.makedirs(d, exist_ok=True)
        open(os.path.join(d, "t.inp"), "w").write(s[: s.index("<output1>")] + outputs(every, 100 if end > 100 else 10, 50 if end > 100 else 10))
