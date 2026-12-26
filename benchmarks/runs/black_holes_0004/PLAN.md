# Black holes with a finest spacing of 0.0039 M: how long a step takes

Written on 25 December 2026, before any run of this plan on a card. (The programs had been tried on emulated cards with small boxes, and the calculated
times below worked out.) A missed criterion is reported as missed; none is moved.

## The question

How long does a coarse step take, and so a time of 1 M, when the finest spacing is 1/256 M = 0.0039 M: on our two computers, and on one, two and four rented
cards? And what do the horizon finder and the spin add during a run?

| Layout | What | Points | Coarse step |
|---|---|---|---|
| A | a pair; 81 points per side, chains of 45, ten levels | 3.2 million, 7.6 with all levels merged | 0.5 M |
| B | a pair; 161 points per side, chains of 89, nine levels | 23.7 million, 52.6 merged | 0.25 M |
| C2 | one hole of mass 1 at rest; eight levels of 201 points per side, the ninth of 353 | 109 million | 0.25 M |

In A and B only a small cube round the centre of each hole has the finest spacing (0.17 M and 0.34 M wide); the horizon lies on coarser levels. In C2 the finest
box is 1.375 M wide and holds the whole horizon at first (radius 0.5 M at t = 0). It grows in these coordinates and leaves the box after about 1 M, so C2 says what such a grid
costs, not that the horizon stays covered. These are measurements of speed: none of the three is shown to give accurate physics here.

## Criteria

**K1, a time worked out from single steps.** A whole run is not made; its time is the sum over its phases of (seconds per M of that phase) × (its length). This is
tested on a run of known time: the first 60 M of the orbiting binary R1 (`known_time_r1.toml`; its boxes merge on one level at about 13 M). The known time is the
"evolution" in the run's last lines; the other is 13 M × phase 0 + 47 M × phase 1, from `decomposition_speed --layout R1 --phases 0,1 --steps 3`, with the same code on the
same cards. **They agree within 10 %,** on one, two and four rented cards, and on each of our own computers' set-ups for which a whole time is given. Where it is missed or was not tested, only seconds
per step are given for that set-up, no whole run. One card runs R1 the ordinary way, as
`roemer run` does by itself; a whole time in blocks on one card rests on the tests in blocks on several. (The earlier test, against a run of 3043 s, was for an older version, which was slower on one card. It does not carry over.)

**K2, a valid time.** A measured time counts only if all of this holds; otherwise it is reported as not valid, with the reason:

1. nothing else ran on the cards: they were idle before the start, and nobody used them until the end;
2. the first step is not counted, and at least one further step is;
3. the counted steps agree within 3 % (the slowest against the fastest). With a single counted step, that one and the first agree within 3 %;
4. every value of the state is finite at the end, and its digest is recorded;
5. commit, cards and number of steps are recorded with it.

A calculated time is never shown as a measured one. A time from a single counted step is marked as such.

**K3, equal values.** The digest of the state after the same number of steps is the same, in every bit, for every number of cards and both ways of running one card that can hold the
grid. For C2 one card of 80 GB is expected to hold it in blocks only (61.9 GB; the ordinary way needs 127 GB): then its blocks are the comparison. If the
time does not suffice for one card, four cards are compared with two, and that is said. If a digest differs, no time of that layout is given, and on the
rented computer rule 3 of `../several_cards/PLAN.md` holds.

**The horizon.** No criterion for its cost, which is what is asked. The numbers count only if a horizon is found, with an irreducible mass within 1 % of 1 for C2, whose hole is at rest.

## Calculated beforehand, seconds per coarse step

With `--estimate --machine ../several_cards/a100-assumed.toml`, from assumed numbers of an A100:

| Layout | 1 card | 2 | 4 | Memory per card on 1 / 2 / 4, in blocks |
|---|---|---|---|---|
| C2 | 498.5 | 251.0 | 126.6 | 61.9 / 31.8 / 16.3 GB |
| A, none merged | 8.9 | 4.5 | 2.8 | 1.6 / 0.9 / 0.5 GB |
| R1, none merged (K1) | 1.29 | 0.66 | 0.40 | |
| R1, one level merged (K1) | 1.74 | 0.89 | 0.52 | |

B's are in `../several_cards/PLAN.md`.

## The rented computer

Part of `../several_cards/run.sh`: the steps `covered`, `covered1`, `known`, `pairs` and `horizons`; order, minutes and dollars are in its PLAN.md.

## Our own two computers

About an hour and a half with nothing else on either card; not part of the rental. C2 does not fit (61.9 GB; the two cards have 40 GB). Both computers need this commit and its
`roemer`, and the same kernels. On the second computer, which goes on listening from one layout to the next:

    roemer assist --listen SECOND:4040 --from FIRST --again

On the first, in this order (`T="--out times.jsonl --commit $(git rev-parse --short=12 HEAD)"`):

    S=target/release/examples/decomposition_speed
    # K1 on one card, then on both
    $S --layout R1 --phases 0,1 --steps 3 --no-parts $T
    roemer run --out known_one known_time_r1.toml | tee known_one.log
    $S --layout R1 --phases 0,1 --steps 3 --computers SECOND:4040 $T
    roemer run --out known_two --computers SECOND:4040 known_time_r1.toml | tee known_two.log
    # A on one card and on both, with the cost of the horizon; B likewise (all levels merged do not fit one card)
    $S --layout A --steps 3 --no-parts --horizon $T
    $S --layout A --steps 3 --horizon --computers SECOND:4040 $T
    $S --layout B --phases 0,1,2,3 --steps 3 --paths blocks --no-parts --horizon $T
    $S --layout B --phases 0,1,2,3,5 --steps 3 --horizon --computers SECOND:4040 $T
    python3 benchmarks/tools/decomposition_time.py times.jsonl --known one 1 known_one.log --known two 2 known_two.log

The two cards are of different makers. Their digest is compared with the single card's as in K3.

## The horizon's cost

`--horizon` does after the timed steps what a run does when it writes the horizon: reads the whole state from the cards, finds the horizon, and works out its spin in both ways. It
gives the seconds of each. A run that does this every n coarse steps takes that much more per n steps. A cannot be started as a run: `roemer` refuses a hole whose
horizon is larger than the finest box round it. Its horizon is therefore only timed this way, on the finest level that holds it (1/32 M; 1/64 M for
the common horizon with all levels merged). Between the two, when no horizon is found, that is said and the times of the steps stay. For C2 `c2_horizon.toml` is such a run as well, with the horizon at every coarse step: its last lines give
the evolution, the reading and the observer separately.
