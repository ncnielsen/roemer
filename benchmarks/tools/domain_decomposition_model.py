"""How long a full black-hole run takes on several GPUs, and what limits it: GPU speed, memory or network.

    python3 benchmarks/tools/domain_decomposition_model.py

A calculation, not a measurement. Two runs with a finest spacing of 1/256 M = 0.0039 M, 250 M long, on the layout of
the release test's binary (R1: half-widths of the boxes, times at which they merge), and one hole with its horizon at
that spacing. The seconds of every phase come from the program's own planner, which cuts the boxes of a real run too:
benchmarks/results/multi_gpu/planned_times.json, written by gpu/examples/planned_times.rs. Here the phases are only added up.
The website's page on domain decomposition is written from these functions.

The planner's constants are fitted to one RTX 4090 (blocks, 22 December 2026): 83 us per box and stage, 13.7 ns per inner
point, 20.6 ns per point of the 3 outermost layers of a refined box, which are filled from the coarser level; and 2.2 ns per
border point packed or unpacked. Assumed: the speeds of the other cards (CARDS), the nominal speed of every connection, 0.1 ms
per message over a network and 0.04 ms in a computer, perfect overlap, merge times of the levels R1 does not have. Left out:
observers and files. Runs on more than two computers are not built.

Until 23 December 2026 this file had a rough planner of its own, with an estimate of what passes between levels.
"""
import json
from functools import lru_cache
from math import ceil, inf, log
from pathlib import Path

PLANNED = Path(__file__).resolve().parents[1] / "results" / "multi_gpu" / "planned_times.json"
RAM_PER_POINT = 350            # the copy of the tree on the processor
CARDS = {"RTX 4090": (1.0, 24), "RX 9070 XT": (1 / 0.6, 16), "H100": (5.2 / 22.5, 80)}   # time relative to the RTX 4090, GB
PCIE, NVLINK = 120.0, 1600.0   # Gbit/s each way
LENGTH = 250.0                 # M
# Measured on one RTX 4090 in the night to 23 December 2026, in blocks: seconds per M with 0, 1, 2 ... merged levels
# (benchmarks/runs/multi_gpu/results_night1). B with everything merged did not fit.
MEASURED = {"A": [25.31, 26.58, 29.13, 34.28, 44.47, 64.86, 105.92], "B": [175.29, 195.35, 235.47, 315.75, 476.73]}


class Run:
    """A binary: `common` boxes of nc³, then a chain of boxes of nch³ round each hole, which merge one after the other."""

    def __init__(self, h0, nc, nch, levels, common=4):
        self.h0, self.nc, self.nch, self.levels, self.common = h0, nc, nch, levels, common

    def boxes(self, merged):
        out = [(l, self.nc, 1) for l in range(self.common)]
        for j, l in enumerate(range(self.common, self.levels)):
            h = self.h0 / 2 ** l
            hw = (self.nch - 1) / 2 * h
            if j < merged:
                half = ceil((min(6.5, 2 * hw * 1.18) / 2 + hw) / (2 * h) - 1e-9) * 2 * h
                out.append((l, round(2 * half / h) + 1, 1))
            else:
                out.append((l, self.nch, 2))
        return out

    def phases(self):
        """Length in M of the phase with 0, 1, 2 ... merged levels (R1's times; deeper levels at 162 M)."""
        ends = [0.0]
        for l in range(self.common, self.levels):
            hw = (self.nch - 1) / 2 * self.h0 / 2 ** l
            ends.append(13 if hw > 2 else 138 if hw > 1 else 158 if hw > 0.5 else 162)
        ends.append(LENGTH)
        return [b - a for a, b in zip(ends, ends[1:])]

    def steps_per_m(self, l):
        return 2 ** l / (0.25 * self.h0)


class Hole(Run):
    def __init__(self, h0, boxes):
        self.h0, self.fixed = h0, boxes

    def boxes(self, merged):
        return self.fixed

    def phases(self):
        return [5.0]


A = Run(2.0, 81, 45, 10)       # R1 at M/32 with 3 more levels
B = Run(1.0, 161, 89, 9)       # R1 at M/64 with 2 more levels
C = Hole(1.0, [(l, 225, 1) for l in range(6)] + [(l, 353, 1) for l in (6, 7, 8)])


RUNS = {"A": A, "B": B, "C": C}


def points(boxes):
    return sum(n ** 3 * m for _, n, m in boxes)


@lru_cache(maxsize=None)
def planned():
    """The planner's phases: {(layout, cards): {Gbit/s: [phase with 0, 1, 2 ... merged levels]}}."""
    data = json.loads(PLANNED.read_text())
    for name, (time, gb) in CARDS.items():
        there = data["cards"][name]
        assert abs(there["speed"] * time - 1) < 1e-3 and there["memory_gb"] == gb, f"{name}: other numbers in {PLANNED.name}"
    out = {}
    for p in data["phases"]:
        speeds = out.setdefault((p["layout"], tuple(p["cards"])), {})
        speeds.setdefault(p["gbit_per_s"] or inf, []).append(p)
    for (name, _), speeds in out.items():
        for g, phases in speeds.items():
            assert [p["merged"] for p in phases] == list(range(len(RUNS[name].phases()))), (name, g)
    return out


def speeds_of(run, cards):
    name = next(k for k, r in RUNS.items() if r is run)
    try:
        return planned()[name, tuple(cards)]
    except KeyError:
        raise KeyError(f"{name} on {' + '.join(cards)} is not in {PLANNED.name}: add it to gpu/examples/planned_times.rs") from None


def seconds_per_m(run, merged, cards, gbit):
    """Between two planned speeds of the connection: a straight line in the logarithms."""
    speeds = speeds_of(run, cards)
    if len(cards) == 1:
        return next(iter(speeds.values()))[merged]["s_per_M"]
    for g in speeds:
        if g == gbit or abs(g / gbit - 1) < 1e-9:
            return speeds[g][merged]["s_per_M"]
    below, above = max((g for g in speeds if g < gbit), default=None), min((g for g in speeds if gbit < g < inf), default=None)
    if below is None or above is None:
        raise ValueError(f"{gbit:g} Gbit/s lies outside the planned speeds of {' + '.join(cards)}")
    a, b, t = speeds[below][merged]["s_per_M"], speeds[above][merged]["s_per_M"], log(gbit / below) / log(above / below)
    return a ** (1 - t) * b ** t


def card_memory(run):
    """GB on one card that holds all of the largest phase, by the program's own count."""
    return sum(next(iter(speeds_of(run, ["RTX 4090"]).values()))[-1]["card_gb"])


def whole_run(run, cards, gbit):
    """(hours, the share of them that an infinitely fast connection would save)."""
    def total(g):
        return sum(seconds_per_m(run, k, cards, g) * p for k, p in enumerate(run.phases()))
    t = total(gbit)
    return t / 3600, 0.0 if len(cards) == 1 else max(0.0, 1 - total(inf) / t)


def short_run(run, cards, gbit, steps=3):
    """Hours of the shortest measurement: `steps` coarse steps in every phase that lasts."""
    return sum(seconds_per_m(run, k, cards, gbit) * steps * 0.25 * run.h0 for k, p in enumerate(run.phases()) if p > 0) / 3600


def fits(run, cards):
    """Does each card hold its share in every phase that lasts, whatever the connection?"""
    return all(p["fits"] for phases in speeds_of(run, cards).values() for p, length in zip(phases, run.phases()) if length > 0)


SETUPS = [(["RTX 4090"], PCIE, "")] + [(["RTX 4090", "RX 9070 XT"], g, "network") for g in (1, 2.5, 10)] + \
         [(["RTX 4090"] * 2, g, "network") for g in (1, 2.5, 5, 10, 25)] + [(["RTX 4090"] * 2, PCIE, "one computer"), (["RTX 4090"] * 4, PCIE, "one computer"),
          (["H100"], PCIE, "")] + [(["H100"] * n, g, "network") for n in (2, 4) for g in (2.5, 10, 25, 100)] + \
         [(["H100"] * 2, NVLINK, "NVLink"), (["H100"] * 4, PCIE, "one computer"), (["H100"] * 4, NVLINK, "NVLink"), (["H100"] * 8, NVLINK, "NVLink")]

if __name__ == "__main__":
    print("one RTX 4090, planned against measured, by merged levels:")
    for name, measured in MEASURED.items():
        off = [100 * (seconds_per_m(RUNS[name], k, ["RTX 4090"], PCIE) / m - 1) for k, m in enumerate(measured)]
        print(f"  {name}: " + ", ".join(f"{v:+.1f} %" for v in off) + ("  within 10 %" if all(abs(v) <= 10 for v in off) else "  MORE THAN 10 % OFF"))
    for name, run in RUNS.items():
        k = len(run.phases())
        lo, hi = points(run.boxes(0)) / 1e6, points(run.boxes(k - 1)) / 1e6
        print(f"\n{name}: {lo:.1f} to {hi:.1f} million points, {card_memory(run):.0f} GB on the cards, {hi * RAM_PER_POINT / 1e3:.0f} GB of RAM; {k} phases {run.phases()}")
        for cards, g, how in SETUPS:
            h, w = whole_run(run, cards, g)
            named = f"{len(cards)} x {cards[0]}" if len(set(cards)) == 1 else " + ".join(cards)
            print(f"  {named:24s} {g:6g} Gbit/s {how:13s} fits {fits(run, cards)!s:5s} {h:7.2f} h, network costs {100 * w:3.0f} %, short run {60 * short_run(run, cards, g):6.1f} min")
