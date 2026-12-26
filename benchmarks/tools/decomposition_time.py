"""Whole-run times from the segments that `gpu/examples/decomposition_speed.rs` timed.

    python3 benchmarks/tools/decomposition_time.py times.jsonl [more.jsonl ...] [--known PATH CARDS LOG]...

For every layout and path: seconds per M of each phase (the mean of the coarse steps after the first), and their sum over
the lengths of the phases. R1's lengths are those of its release run (0.12.0: boxes merged at 13, 138 and 158 M of 250);
those of A and B come from `domain_decomposition_model.py`, where the merge times of the levels R1 does not have are an
assumption. R1 on one card's tree is compared with that run's 3043 s of evolution: within 10 %, a mark fixed on
22 December 2026 before any segment was run (`plan_multi_gpu.md`, 4a). If it is missed, or not measured, the other whole
times must not be published.

`--known one 1 run.log` compares with a run of known time made with the same code on the same cards instead: LOG is what
`roemer run` wrote for `benchmarks/runs/black_holes_0004/known_time_r1.toml` (60 M: 13 with no level merged, 47 with one; PLAN.md there,
K1, the same 10 %). PATH and CARDS as in the segments: one, blocks, or two (blocks on two computers; CARDS counts those of both). The test against
3043 s, whose code was older, is then left out. Times that are not valid (K2 there) are named. Exit status: 1 if the mark is missed or two paths of a layout ended in different states.
"""
import json
import re
import sys

import domain_decomposition_model as model

R1_PHASES = [13.0, 125.0, 20.0, 92.0]
R1_MEASURED, R1_MARK = 3043.0, 0.10
# the runs of known time, by layout: how long each phase lasts in them (R1: known_time_r1.toml; C2, C2tiny: runs of two coarse steps)
KNOWN = {"R1": [13.0, 47.0], "C2": [0.5], "C2tiny": [0.5]}
AGREE = 0.03
SCHEDULES = {"R1": R1_PHASES, "A": model.A.phases(), "B": model.B.phases()}


def read(paths):
    """{(layout, path, cards): {merged: line}} of the `layout` lines; a later line replaces an earlier one, but a refusal or a
    failure does not replace a measurement."""
    out = {}
    for path in paths:
        with open(path, encoding="utf-8") as f:
            for text in filter(str.strip, f):
                line = json.loads(text)
                if line["kind"] != "layout":
                    continue
                phases = out.setdefault((line["layout"], "two" if line.get("computers") == 2 else line["path"], line["cards"]), {})
                if "step_s" in line or "step_s" not in phases.get(line["merged"], {}):
                    phases[line["merged"]] = line
    return out


def seconds_per_m(line):
    steps = line["step_s"][1:]
    return sum(steps) / len(steps) / line["coarse_step_M"]


def whole_run(phases, schedule):
    """(seconds, []) or (None, the phases that last and were not measured)."""
    missing = [k for k, length in enumerate(schedule) if length > 0 and "step_s" not in phases.get(k, {})]
    if missing:
        return None, missing
    return sum(length * seconds_per_m(phases[k]) for k, length in enumerate(schedule) if length > 0), []


def not_valid(line):
    """Why the time of this line does not count (K2 of black_holes_0004/PLAN.md), or None. That the cards were idle, a line cannot say."""
    steps = line["step_s"]
    compared = steps if len(steps) == 2 else steps[1:]
    if len(steps) < 2:
        return "no counted step"
    if max(compared) > (1 + AGREE) * min(compared):
        return f"its steps differ by {100 * (max(compared) / min(compared) - 1):.1f} %"
    if not line["finite"]:
        return "the state is not finite"
    return None if line.get("digest") else "no digest"


def evolution(log):
    """The seconds of evolution that `roemer run` gives in its last lines; None if the run did not end."""
    found = re.findall(r"time per phase:.*?evolution: ([0-9.]+) s", log)
    return float(found[-1]) if found else None


def known(phases, layout, log):
    """(seconds from the segments, seconds of the run, relative difference), or None if either is missing."""
    seconds, run = whole_run(phases, KNOWN[layout])[0], evolution(log)
    return (seconds, run, seconds / run - 1) if seconds and run else None


def r1_check(seconds):
    """(relative difference from the measured run, whether it is within the mark)."""
    off = seconds / R1_MEASURED - 1
    return off, abs(off) <= R1_MARK


def differing(runs):
    """Layouts whose paths ended in different states after the same steps."""
    states = {}
    for (layout, _, _), phases in runs.items():
        for merged, line in phases.items():
            if "digest" in line:
                states.setdefault((layout, merged, len(line["step_s"])), set()).add(line["digest"])
    return [k[:2] for k, v in states.items() if len(v) > 1]


def report(runs, tested=()):
    """(the text, whether R1's mark is met: None if not measured). `tested`: (path, cards, log) of runs of known time."""
    out, met = [], None
    for (layout, path, cards), phases in sorted(runs.items()):
        schedule = SCHEDULES.get(layout, [0.0] * (max(phases) + 1))
        out.append(f"{layout}, {'one card, present tree' if path == 'one' else f'blocks, {cards} card(s)' + (' of two computers' if path == 'two' else '')}")
        for k, length in enumerate(schedule):
            line = phases.get(k, {})
            what = f"  {k} merged levels, {length:5.0f} M: "
            if "step_s" in line:
                memory = " + ".join(f"{b / 1e9:.1f}" for b in line["memory_driver"])
                what += f"{seconds_per_m(line):8.2f} s per M, {line['ns_per_point_stage']:5.2f} ns per point and stage, {memory} GB on the card"
                why = not_valid(line)
                what += f"; NOT VALID: {why}" if why else "; a single counted step" if len(line["step_s"]) == 2 else ""
            else:
                what += next((f"{how}: {line[how]}" for how in ("refused", "failed") if how in line), "not measured")
            out.append(what)
        if layout not in SCHEDULES:
            continue
        seconds, missing = whole_run(phases, schedule)
        if seconds is None:
            out.append(f"  whole run: unknown, phases {missing} are missing")
            continue
        out.append(f"  whole run of {sum(schedule):.0f} M, evolution alone: {seconds:.0f} s = {seconds / 3600:.2f} h")
        if layout == "R1" and not tested:
            off, within = r1_check(seconds)
            text = f"  against the measured {R1_MEASURED:.0f} s: {100 * off:+.1f} %"
            if path == "one":
                met = within
                text += f", mark {100 * R1_MARK:.0f} %: {'met' if within else 'MISSED'}"
            else:
                text += " (a gain, not a test: that run was made on the present tree)"
            out.append(text)
            shift = [phases[k].get("shift_download_s", 0.0) / phases[k]["coarse_step_M"] * length for k, length in enumerate(schedule)]
            out.append(f"  the run also read the shift after every coarse step, within its evolution time: here {sum(shift):.0f} s more, not in the sum")
    out += [f"{layout} with {merged} merged levels: the paths' states DIFFER" for layout, merged in differing(runs)]
    missing_one = False
    for path, cards, log in tested:
        found = known(runs.get(("R1", path, cards), {}), "R1", log)
        if found is None:
            out.append(f"known time, {path} on {cards} card(s): the segments or the run are missing; publish no whole time")
            missing_one = True
            continue
        within = abs(found[2]) <= R1_MARK
        out.append(f"known time, {path} on {cards} card(s): {found[0]:.0f} s from the segments, {found[1]:.0f} s in the run: {100 * found[2]:+.1f} %, mark {100 * R1_MARK:.0f} %: {'met' if within else 'MISSED: publish no whole time for these cards'}")
        met = within and met is not False
    if tested:
        return "\n".join(out), None if missing_one and met else met
    if met is None:
        out.append("R1 on the present tree is not complete: the extrapolation is untested, publish no whole time")
    elif not met:
        out.append("The mark is missed: publish no whole time until the cause is known")
    return "\n".join(out), met


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    files, tested, args = [], [], sys.argv[1:]
    while args:
        if args[0] == "--known":
            with open(args[3], encoding="utf-8") as f:
                tested.append((args[1], int(args[2]), f.read()))
            args = args[4:]
        else:
            files.append(args.pop(0))
    found = read(files)
    text, met = report(found, tested)
    print(text)
    sys.exit(1 if met is False or differing(found) else 0)
