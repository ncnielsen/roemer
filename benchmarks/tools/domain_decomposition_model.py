"""How long a full black-hole run takes on several GPUs, and what limits it: GPU speed, memory or network.

    python3 benchmarks/tools/domain_decomposition_model.py

A calculation, not a measurement. Two runs with a finest spacing of 1/256 M = 0.0039 M, 250 M long, on the layout of
the release test's binary (R1: half-widths of the boxes, times at which they merge), and one hole with its horizon at
that spacing. For every level: points x steps x 4 stages x time per point, shared by the cards' speed; the borders are
sent while the inside is computed; the values passed between levels are not hidden. The website's page on domain
decomposition is written from these functions.

Measured on the RTX 4090 (blocks, 22 December 2026): 83 us per box and stage, 13.7 ns per inner point, 20.6 ns per point
of the 3 outermost layers of a refined box, which are filled from the coarser level. The present one-card program needs
22.5 ns per point (fitted to R1, 3043 s). Assumed: the RX 9070 XT is slower by the ratio of the plain-grid tests (22.2 / 13.3),
the H100 quicker by the ratio of two refined runs (22.5 / 5.2); PCIe 15 GB/s and NVLink 200 GB/s each way, 0.1 ms per
exchange over a network and 0.04 ms in a computer, perfect overlap, merge times of the levels R1 does not have. Parent and
child are cut at the same places, so little passes between levels on different cards (2 % for equal cards, 12 % otherwise,
an estimate); that is planned, not built. For every level the quickest is taken of: cut by speed, one whole box per card,
everything on the fastest card. Left out: observers and files.

Checked on 23 December 2026 on one RTX 4090: every phase of A and five of six of B, measured, take 3 to 5 % less than
calculated here.

Corrected on 23 December 2026: the first version used the one-card program's 22.5 ns throughout, counted the traffic
between levels twice, took the cuts of the levels as independent, and always cut every level.
"""
from math import ceil, log2

BYTES = 22 * 8                 # one state at a point
RAM_PER_POINT = 350            # the copy of the tree on the processor
CARDS = {"RTX 4090": (1.0, 24), "RX 9070 XT": (22.2 / 13.3, 16), "H100": (5.2 / 22.5, 80)}   # time relative to the RTX 4090, GB
LAUNCH, INNER, EDGE = 83e-6, 13.7e-9, 20.6e-9
PCIE, NVLINK = 120.0, 1600.0   # Gbit/s each way
LENGTH = 250.0                 # M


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


def points(boxes):
    return sum(n ** 3 * m for _, n, m in boxes)


def card_memory(run):
    """GB on all cards together in the largest phase: fitted to the block program's own estimates (within 2 %), which its
    measured use confirms."""
    bx = run.boxes(len(run.phases()) - 1)
    return (2.42 * points(bx) + 1.9 * max(n ** 3 * m for _, n, m in bx)) * BYTES / 1e9


def box_time(n, refined):
    """Seconds of one stage of a whole box on an RTX 4090."""
    inner = max(n - 6, 0) ** 3 if refined else n ** 3
    return LAUNCH + inner * INNER + (n ** 3 - inner) * EDGE


def exchange(n, g):
    """Bytes each card sends (and receives) per stage when a box of n³ points is shared by g cards."""
    cuts = max(1, round(log2(g)))                                    # halves, quarters, eighths
    dims = [n / 2 if a < cuts else n for a in range(3)]
    return sum(3 * dims[(a + 1) % 3] * dims[(a + 2) % 3] for a in range(cuts)) * BYTES


def level(n, m, refined, cards, gbit, one_holds_all):
    """Seconds for one step of a level: the quickest way to share its m boxes."""
    times, g = sorted(CARDS[c][0] for c in cards), len(cards)
    rate, equal, one = sum(1 / t for t in times), times[0] == times[-1], box_time(n, refined)
    alone = 4 * m * one * times[0]
    if g == 1:
        return alone
    ways = [alone] if one_holds_all else []                          # everything on the fastest card
    bw, delay = gbit * 1e9 / 8, 0.04e-3 if gbit >= PCIE else 0.1e-3
    if m == 2 and g == 2:
        ways.append(4 * one * times[-1])                             # one whole box per card
    send = exchange(n, g / m if equal and g > m else g) / bw + delay
    crossing = 0.02 if equal else 0.12
    between = 0.0
    if refined:       # per step: the restricted points every other step; the parent's values for the edge, three states in two steps
        between = (((n - 12) / 2) ** 3 * m * 0.5 + 1.5 * 6 * (n / 2 + 2) ** 2 * 5 * m) * crossing * BYTES / bw / g
    if not (equal and g <= m):
        ways.append(4 * max(m * one / rate, send) + between)   # cut by speed
    return min(ways)


def seconds_per_m(run, merged, cards, gbit):
    alone = card_memory(run) <= max((1 / CARDS[c][0], CARDS[c][1]) for c in cards)[1]
    return sum(run.steps_per_m(l) * level(n, m, l > 0, cards, gbit, alone) for l, n, m in run.boxes(merged))


def whole_run(run, cards, gbit):
    """(hours, the share of them that an infinitely fast connection would save)."""
    def total(g):
        return sum(seconds_per_m(run, k, cards, g) * p for k, p in enumerate(run.phases()))
    t = total(gbit)
    return t / 3600, 1 - total(1e9) / t


def short_run(run, cards, gbit, steps=3):
    """Hours of the shortest measurement: `steps` coarse steps in every phase that lasts."""
    return sum(seconds_per_m(run, k, cards, gbit) * steps * 0.25 * run.h0 for k, p in enumerate(run.phases()) if p > 0) / 3600


def fits(run, cards):
    """Does each card hold its share (by speed)?"""
    rate, need = sum(1 / CARDS[c][0] for c in cards), card_memory(run)
    return all(need / CARDS[c][0] / rate <= CARDS[c][1] for c in cards)


SETUPS = [(["RTX 4090"], PCIE, "")] + [(["RTX 4090", "RX 9070 XT"], g, "network") for g in (2.5,)] + \
         [(["RTX 4090"] * 2, g, "network") for g in (1, 2.5, 10, 25)] + [(["RTX 4090"] * 2, PCIE, "one computer"), (["RTX 4090"] * 4, PCIE, "one computer"),
          (["H100"], PCIE, "")] + [(["H100"] * 2, g, "network") for g in (2.5, 10, 25, 100)] + [(["H100"] * 4, PCIE, "one computer"), (["H100"] * 4, NVLINK, "NVLink"), (["H100"] * 8, NVLINK, "NVLink")]

if __name__ == "__main__":
    for name, run in (("A", A), ("B", B), ("C", C)):
        k = len(run.phases())
        lo, hi = points(run.boxes(0)) / 1e6, points(run.boxes(k - 1)) / 1e6
        print(f"\n{name}: {lo:.1f} to {hi:.1f} million points, {card_memory(run):.0f} GB on the cards, {hi * RAM_PER_POINT / 1e3:.0f} GB of RAM; {k} phases {run.phases()}")
        for cards, g, how in SETUPS:
            h, w = whole_run(run, cards, g)
            print(f"  {' + '.join(cards):45s} {g:6g} Gbit/s {how:13s} fits {fits(run, cards)!s:5s} {h:7.2f} h, network costs {100 * w:3.0f} %, short run {60 * short_run(run, cards, g):6.1f} min")
