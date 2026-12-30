"""The other code's input files for ../PLAN.md, from its two shipped files: inputs.py KerrSchild.yaml Ringdown.yaml FOLDER [T_END]

The excised sphere follows the hole by the code's own control of place, shape and size, with the settings of its ringdown file."""
import os
import re
import sys

FACES, SLAB = (1.5, 2.5, 5.0, 10.0, 20.0, 35.0, 60.0), 0.1
POINTS = {"coarse": 7, "fine": 9}
SPEEDS = {"rest": 0.0, "v02": 0.02, "v05": 0.05, "v1": 0.1}
GAUGES = {"damped": "      DampedHarmonic:\n        SpatialDecayWidth: 17.0152695482514\n        Amplitudes: [1.0, 0.0, 1.0]\n        Exponents: [2, 2, 2]\n", "harmonic": " Harmonic\n"}


def swap(s, old, new):
    assert s.count(old) == 1, (s.count(old), old)
    return s.replace(old, new)


def part(s, first, last):
    a = s.index(first)
    return s[a:s.index(last, a)]


def norms(name, blocks):
    q = "".join(f"            - Name: PointwiseL2Norm({n}Constraint)\n              NormType: L2IntegralNorm\n              Components: Sum\n" for n in ("Gauge", "ThreeIndex", "FourIndex"))
    return f"      - ObserveNorms:\n          SubfileName: {name}\n          TensorsToObserve:\n{q}          BlocksToObserve: {blocks}\n          ReductionScope: WholeDomain\n"


def text(example, ringdown, gauge, speed, points, t_end):
    s = "Executable: EvolveGhSingleBlackHole\n" + example[example.index("\n---\n"):]
    s = swap(s, "    Velocity: [0.0, 0.0, 0.0]", f"    Velocity: [{speed}, 0.0, 0.0]")
    s = swap(s, "InitialSlabSize: 0.001", f"InitialSlabSize: {SLAB}")
    s = swap(s, part(s, "    AdamsBashforth:", "\nAmr:"), "    AdamsMoultonPcMonotonic:\n      Order: 4\n")      # the ringdown file's, needed for the control
    s = swap(s, "InnerRadius: &InnerRadius 1.9", f"InnerRadius: &InnerRadius {FACES[0]}")
    s = swap(s, "OuterRadius: 2.3", f"OuterRadius: {FACES[-1]}")
    s = swap(s, "        DirichletAnalytic:\n          AnalyticPrescription: *InitialData\n", "        DemandOutgoingCharSpeeds:\n")
    s = swap(s, "InitialRefinement: 0", "InitialRefinement: [1, 1, 0]")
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
    s = swap(s, "      DirichletAnalytic:\n        AnalyticPrescription: *InitialData\n", "      ConstraintPreservingBjorhus:\n        Type: ConstraintPreservingPhysical\n        IncomingWaveProfile: None\n")
    s = swap(s, "    GaugeCondition:\n      AnalyticChristoffel:\n        AnalyticPrescription: *InitialData\n", "    GaugeCondition:" + ("" if gauge == "harmonic" else "\n") + GAUGES[gauge])
    s = swap(s, "        Constant: 0.001\n        Amplitude: 3.0\n", "        Constant: 1.0\n        Amplitude: 0.0\n")                 # gamma0 = 1, as ours
    a = s.index("EventsAndTriggersAtSlabs:")
    every = lambda n: f"  - Trigger:\n      Slabs:\n        EvenlySpaced:\n          Interval: {n}\n          Offset: 0\n    Events:\n"
    per = lambda t: round(t / SLAB)
    s = s[:a] + "EventsAndTriggersAtSlabs:\n" + every(per(0.5)) \
        + "      - ObserveTimeStep:\n          SubfileName: TimeSteps\n          PrintTimeToTerminal: True\n          ObservePerCore: False\n" \
        + norms("Near", "[Shell0, Shell1]") + norms("All", "All") + "      - ApparentHorizon\n" \
        + every(per(5)) + "      - ErrorIfDataTooBig:\n          Threshold: 1000\n          VariablesToCheck: [SpacetimeMetric]\n" \
        + f"  - Trigger:\n      Slabs:\n        Specified:\n          Values: [{per(t_end)}]\n    Events:\n      - Completion\n" \
        + "  - Trigger: Always\n    Events:\n      - CleanFunctionsOfTime\n\n" + s[s.index("EventsAndTriggersAtSteps:"):]
    s = swap(s, "BlocksForHorizonFind: All", "BlocksForHorizonFind: [Shell0]")
    for name in ("Translation", "Shape", "Size"):
        s = swap(s, f"  {name}: None\n" if f"  {name}: None\n" in s else f"  {name}: None", part(ringdown[ringdown.index("ControlSystems:"):] + "\n", f"  {name}:\n", {"Translation": "  Shape:\n", "Shape": "  Size:\n", "Size": "\nResourceInfo:"}[name]).rstrip("\n") + "\n")
    return re.sub(r'"GhKerrSchild(\w+)"', r'"\1"', s)


if __name__ == "__main__":
    example, ringdown, folder = open(sys.argv[1]).read(), open(sys.argv[2]).read(), sys.argv[3]
    t_end = float(sys.argv[4]) if len(sys.argv) > 4 else 50.0
    for gauge in GAUGES:
        for grid, points in POINTS.items():
            for name, speed in SPEEDS.items():
                d = os.path.join(folder, f"{gauge}_{name}_{grid}")
                os.makedirs(d, exist_ok=True)
                open(os.path.join(d, "in.yaml"), "w").write(text(example, ringdown, gauge, speed, points, t_end))
