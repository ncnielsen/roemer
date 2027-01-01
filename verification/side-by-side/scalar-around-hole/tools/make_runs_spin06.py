"""Parameter files of ../PLAN_SPIN06.md for GRFolres' example KerrBH4dST: make_runs_spin06.py FOLDER
The settings are those of make_runs.py. Only the spin, the grid of the finest run, the end of the gate and the time between saved states are other ones (section 4 of the plan)."""
import os, re, sys
from make_runs import make

# name: cells along an edge, end time, steps of the coarsest level between two saved states (about half an hour)
RUNS = {"a06_gate": (64, 24.0, 25), "a06_coarse": (64, 160.0, 25), "a06_fine": (96, 160.0, 13), "a06_finest": (128, 160.0, 13)}


def text(name):
    cells, end, saved = RUNS[name]
    return re.sub(r"checkpoint_interval = \d+", f"checkpoint_interval = {saved}", make(cells, 0.6, end=end))


if __name__ == "__main__":
    for n in RUNS:
        with open(os.path.join(sys.argv[1], n + ".txt"), "w") as f: f.write(text(n))
