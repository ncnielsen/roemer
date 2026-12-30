"""GR-Athena++'s input files for ../PLAN.md: inputs.py FOLDER [--half] writes FOLDER/<run>/t.inp. --half: z >= 0 only, mirrored (only if the trial of section 5 allows it)."""
import importlib.util, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
s = importlib.util.spec_from_file_location("check_inputs", os.path.join(HERE, "../../star-at-rest-check/tools/inputs.py")); one = importlib.util.module_from_spec(s); s.loader.exec_module(one)
EDGE, LEVELS = 96, 4                                     # boxes to 96, 48, 24, 12, as the run files migration_refined_h025 and _h020
RUNS = {"m025": (0.25, True, "mc"), "m020": (0.20, True, "mc"), "o025": (0.25, False, "wenoz"), "o020": (0.20, False, "wenoz")}


def text(h, matched, scheme, half, end=900):
    n = round(2 * EDGE / (h * 2 ** (LEVELS - 1))); s = one.settings()(EDGE, n, n // 4, matched, scheme, False, end, 1)
    def swap(a, b):
        nonlocal s
        assert s.count(a) == 1, a; s = s.replace(a, b)
    swap("rhoc = 1.28e-3", "rhoc = 7.993e-3"); swap("refinement = none", f"refinement = static\nnumlevel = {LEVELS}" + ("\nbitant = true" if half else ""))
    if half:
        swap(f"nx3 = {n}\nx3min = -{EDGE}", f"nx3 = {n // 2}\nx3min = 0.0"); swap("ix3_bc = gr_sommerfeld", "ix3_bc = reflecting")
    boxes = ""
    for l in range(1, LEVELS):
        w = EDGE / 2 ** l - 0.01
        boxes += f"<refinement{l}>\nlevel = {l}\n" + "".join(f"x{a}min = {0.01 if half and a == 3 else -w}\nx{a}max = {w}\n" for a in (1, 2, 3))
    return s[: s.index("<output1>")] + boxes + one.outputs(1.0, 100, 50)


if __name__ == "__main__":
    half = "--half" in sys.argv; folder = [a for a in sys.argv[1:] if a != "--half"][0]
    for run, (h, matched, scheme) in RUNS.items():
        d = os.path.join(folder, run); os.makedirs(d, exist_ok=True); open(os.path.join(d, "t.inp"), "w").write(text(h, matched, scheme, half))
