"""Both codes' input files for ../PLAN.md: inputs.py KerrSchild.yaml Ringdown.yaml FOLDER [T_END [KIND]]

The two .yaml files are SpECTRE's own. Writes FOLDER/spectre/<speed>_<grid>/in.yaml and FOLDER/roemer/<speed>_<grid>.toml.
KIND is the name of the harmonic start in Roemer's run file; without it the files keep a marked blank, which `roemer check` refuses.
SpECTRE needs the option `Velocity` of its harmonic hole, a change to our own copy (../PLAN.md, section 2).
In both codes the excised sphere follows the hole and its horizon: SpECTRE by its control of place, shape and size with the settings of its ringdown file."""
import os
import re
import sys

LOOK = (40.0, 50.0)                                            # the moving hole's mass is judged here: section 8
FACES, SLAB = (0.75, 1.5, 2.4, 4.8, 9.6, 19.2, 40.0, 89.6), 0.1        # the outer edge of both codes: 89.6; the metric is judged from 1.5 to 2.4
POINTS = {"coarse": 7, "fine": 9}
SPEEDS = {"rest": 0.0, "v1": 0.1}
SIDE = {"coarse": 57, "fine": 113}                                      # ours: points a side of six nested cubes, the smallest 5.6 wide: 0.1 and 0.05
BLANK = "<<NAME OF THE HARMONIC START: fill in from next/harmonic-start-0.19>>"


def swap(s, old, new):
    assert s.count(old) == 1, (s.count(old), old)
    return s.replace(old, new)


def part(s, first, last):
    a = s.index(first)
    return s[a:s.index(last, a)]


def norms(name, blocks):
    wanted = [f"PointwiseL2Norm({n}Constraint)" for n in ("Gauge", "ThreeIndex", "FourIndex")] + ["Error(SpacetimeMetric)"]
    q = "".join(f"            - Name: {n}\n              NormType: L2IntegralNorm\n              Components: Sum\n" for n in wanted)
    return f"      - ObserveNorms:\n          SubfileName: {name}\n          TensorsToObserve:\n{q}          BlocksToObserve: {blocks}\n          ReductionScope: WholeDomain\n"


def spectre(example, ringdown, speed, points, t_end):
    s = "Executable: EvolveGhSingleBlackHole\n" + example[example.index("\n---\n"):]
    s = swap(s, "  GeneralizedHarmonic(KerrSchild):\n", "  GeneralizedHarmonic(HarmonicSchwarzschild):\n")
    s = swap(s, "    Spin: [0.0, 0.0, 0.0]\n", "")
    s = swap(s, "    Velocity: [0.0, 0.0, 0.0]", f"    Velocity: [{speed}, 0.0, 0.0]")
    s = swap(s, "InitialSlabSize: 0.001", f"InitialSlabSize: {SLAB}")
    s = swap(s, part(s, "    AdamsBashforth:", "\nAmr:"), "    AdamsMoultonPcMonotonic:\n      Order: 4\n")      # the ringdown file's, needed for the control
    s = swap(s, "InnerRadius: &InnerRadius 1.9", f"InnerRadius: &InnerRadius {FACES[0]}")
    s = swap(s, "OuterRadius: 2.3", f"OuterRadius: {FACES[-1]}")
    s = swap(s, "        DirichletAnalytic:\n          AnalyticPrescription: *InitialData\n", "        DemandOutgoingCharSpeeds:\n")
    s = swap(s, "InitialRefinement: 0", "InitialRefinement: [1, 1, 0]")      # 24 elements a shell
    s = swap(s, "InitialGridPoints: 5", f"InitialGridPoints: [{points}, {points}, {points}]")
    s = swap(s, "RadialPartitioning: []", f"RadialPartitioning: {list(FACES[1:-1])}")
    s = swap(s, "RadialDistribution: [Logarithmic]", f"RadialDistribution: [{', '.join(['Logarithmic'] * (len(FACES) - 1))}]")
    s = swap(s, "    TimeDependentMaps: None\n", f"""    TimeDependentMaps:
      InitialTime: 0.0
      ShapeMap:
        LMax: 8
        CoefficientTruncationLimit: 1e-12
        InitialValues: Spherical
        SizeInitialValues: [0.0, 0.0, 0.0]
      RotationMap: None
      ExpansionMap: None
      TranslationMap:
        InitialValues: [[0.0, 0.0, 0.0], [{speed}, 0.0, 0.0], [0.0, 0.0, 0.0]]
      TransitionRotScaleTrans: True
      NumberOfRadialShellsWithShapeMap: Auto
""")
    s = swap(s, "    GaugeCondition:\n      AnalyticChristoffel:\n        AnalyticPrescription: *InitialData\n", "    GaugeCondition: Harmonic\n")
    s = swap(s, "        Constant: 0.001\n        Amplitude: 3.0\n", "        Constant: 1.0\n        Amplitude: 0.0\n")                 # gamma0 = 1, as ours
    a = s.index("EventsAndTriggersAtSlabs:")
    every = lambda n: f"  - Trigger:\n      Slabs:\n        EvenlySpaced:\n          Interval: {n}\n          Offset: 0\n    Events:\n"
    per = lambda t: round(t / SLAB)
    named = lambda steps: f"  - Trigger:\n      Slabs:\n        Specified:\n          Values: {list(steps)}\n    Events:\n"      # "Offset" does not keep the search from the start (PLAN.md, section 5)
    s = s[:a] + "EventsAndTriggersAtSlabs:\n" + every(per(0.5)) \
        + "      - ObserveTimeStep:\n          SubfileName: TimeSteps\n          PrintTimeToTerminal: True\n          ObservePerCore: False\n" \
        + norms("Near", "[Shell1]") + norms("All", "All") \
        + (named(range(per(LOOK[0]), per(LOOK[1]) + 1, per(0.5))) if speed else every(per(0.5))) + "      - ApparentHorizon\n" \
        + every(per(5)) + "      - ErrorIfDataTooBig:\n          Threshold: 1000\n          VariablesToCheck: [SpacetimeMetric]\n" \
        + f"  - Trigger:\n      Slabs:\n        Specified:\n          Values: [{per(t_end)}]\n    Events:\n      - Completion\n" \
        + "  - Trigger: Always\n    Events:\n      - CleanFunctionsOfTime\n\n" + s[s.index("EventsAndTriggersAtSteps:"):]
    s = swap(s, "          Radius: 2.2\n", "          Radius: 1.05\n")            # the horizon is at 1
    s = swap(s, "BlocksForHorizonFind: All", "BlocksForHorizonFind: [Shell0]")
    if speed:   # the search that measures keeps its centre in space, and the hole leaves it (PLAN.md, section 4); it starts only 0.3M or less from the hole (section 6); the one that steers moves with the hole
        block = part(s, "  ApparentHorizon: &Ah\n", "  ControlSystemSingleAh: *Ah\n")
        here = swap(block, "          Center: *Center\n", f"          Center: [{speed * LOOK[0] + (0.25 if speed else 0.0):g}, 0.0, 0.0]\n").replace(": &Ah\n", ":\n")
        steers = swap(block, "&LMax 8", "*LMax").replace("  ApparentHorizon: &Ah\n", "  ControlSystemSingleAh: &Ah\n")
        s = swap(swap(s, block, here), "  ControlSystemSingleAh: *Ah\n", steers)
    for name in ("Translation", "Shape", "Size"):
        s = swap(s, f"  {name}: None\n" if f"  {name}: None\n" in s else f"  {name}: None", part(ringdown[ringdown.index("ControlSystems:"):] + "\n", f"  {name}:\n", {"Translation": "  Shape:\n", "Shape": "  Size:\n", "Size": "\nResourceInfo:"}[name]).rstrip("\n") + "\n")
    return re.sub(r'"GhKerrSchild(\w+)"', r'"\1"', s)


def roemer(speed, side, t_end, kind):
    h = 5.6 / (side - 1)
    step = 0.125 * 32 * h
    end = round(t_end / 0.8) * 0.8                                       # a whole number of steps on both grids
    end += 0.8 if end < t_end else 0.0
    return f"""format = 4
defaults = "0.17"
system = "vacuum"
[grid]
spacing = {32 * h!r}      # of the coarsest cube; {h:.4f} at the hole
points = {side}
levels = 6
[grid.follow]
body = 1
[boundary]
kind = "sommerfeld"
[initial_data]
kind = "{kind}"
mass = 1.0
position = [0.0, 0.0, 0.0]
velocity = [{speed}, 0.0, 0.0]
[gauge]
source = "harmonic"
[evolution]
formulation = "gh"
t_end = {end:.1f}
courant = 0.125
dissipation = 0.5
shift_term = true
[evolution.damping]
gamma0 = 1.0
[[excision]]
body = 1
radius = 0.6
from_horizon = true
buffer = 0.6
scheme = "copy"
[checkpoint]
keep_last = true
[device]
kind = "gpu"
[[observe]]
kind = "constraints"
every = {step!r}
[[observe]]
kind = "horizon"          # it sets the excised sphere, so at every step
every = {step!r}
[[observe]]
kind = "metric_error"
every = {step!r}
r_min = 1.5
r_max = 2.4
"""


if __name__ == "__main__":
    example, ringdown, folder = open(sys.argv[1]).read(), open(sys.argv[2]).read(), sys.argv[3]
    t_end = float(sys.argv[4]) if len(sys.argv) > 4 else 50.0
    kind = sys.argv[5] if len(sys.argv) > 5 else BLANK
    os.makedirs(f"{folder}/roemer", exist_ok=True)
    for grid in POINTS:
        for name, speed in SPEEDS.items():
            d = f"{folder}/spectre/{name}_{grid}"
            os.makedirs(d, exist_ok=True)
            open(f"{d}/in.yaml", "w").write(spectre(example, ringdown, speed, POINTS[grid], t_end))
            open(f"{folder}/roemer/{name}_{grid}.toml", "w").write(roemer(speed, SIDE[grid], t_end, kind))
