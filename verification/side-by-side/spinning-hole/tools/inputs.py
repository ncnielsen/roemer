"""SpECTRE's input files for ../PLAN.md, made from its own example: inputs.py KerrSchild.yaml FOLDER [T_END]"""
import os, re, sys
example, folder = open(sys.argv[1]).read(), sys.argv[2]
T_END = float(sys.argv[3]) if len(sys.argv) > 3 else 1000.0
SLAB, FACES = 0.5, (1.5, 2.1, 4.2, 8.4, 16.0, 32.0)


def swap(s, old, new):
    assert s.count(old) == 1, (s.count(old), old)
    return s.replace(old, new)


def norms(name, blocks):
    q = "\n".join(f"            - Name: {n}\n              NormType: L2IntegralNorm\n              Components: Sum" for n in
                  ("PointwiseL2Norm(GaugeConstraint)", "PointwiseL2Norm(ThreeIndexConstraint)", "PointwiseL2Norm(FourIndexConstraint)", "Error(SpacetimeMetric)"))
    return f"      - ObserveNorms:\n          SubfileName: {name}\n          TensorsToObserve:\n{q}\n          BlocksToObserve: {blocks}\n          ReductionScope: WholeDomain\n"


def text(run, points):
    s = "Executable: EvolveGhSingleBlackHole\n" + example[example.index("\n---\n"):]
    s = swap(s, "Spin: [0.0, 0.0, 0.0]", "Spin: [0.1, 0.2, 0.3]")
    s = swap(s, "InitialSlabSize: 0.001", f"InitialSlabSize: {SLAB}")
    s = swap(s, "InitialTimeStep: 0.0002", "InitialTimeStep: 0.002")
    s = swap(s, "InnerRadius: &InnerRadius 1.9", f"InnerRadius: &InnerRadius {FACES[0]}")
    s = swap(s, "OuterRadius: 2.3", f"OuterRadius: {FACES[-1]}")
    s = swap(s, "      ExciseWithBoundaryCondition:\n        DirichletAnalytic:\n          AnalyticPrescription: *InitialData\n", "      ExciseWithBoundaryCondition:\n        DemandOutgoingCharSpeeds:\n")
    s = swap(s, "InitialRefinement: 0", "InitialRefinement: [1, 1, 0]")                      # 6 x 4 elements a shell
    s = swap(s, "InitialGridPoints: 5", f"InitialGridPoints: [{points}, {points}, {points}]")
    s = swap(s, "RadialPartitioning: []", f"RadialPartitioning: {list(FACES[1:-1])}")
    s = swap(s, "RadialDistribution: [Logarithmic]", f"RadialDistribution: [{', '.join(['Logarithmic'] * (len(FACES) - 1))}]")
    if run == "C":
        s = swap(s, "    OuterBoundaryCondition:\n      DirichletAnalytic:\n        AnalyticPrescription: *InitialData\n", "    OuterBoundaryCondition:\n      ConstraintPreservingBjorhus:\n        Type: ConstraintPreservingPhysical\n        IncomingWaveProfile: None\n")
    if run == "A":
        s = swap(s, "    DampingFunctionGamma0:\n      GaussianPlusConstant:\n        Constant: 0.001\n        Amplitude: 3.0\n", "    DampingFunctionGamma0:\n      GaussianPlusConstant:\n        Constant: 1.0\n        Amplitude: 0.0\n")
    every = lambda n: f"  - Trigger:\n      Slabs:\n        EvenlySpaced:\n          Interval: {n}\n          Offset: 0\n    Events:\n"
    a, b = s.index("EventsAndTriggersAtSlabs:"), s.index("EventsAndTriggersAtSteps:")
    shells = "".join(norms(f"Shell{i}", f"[Shell{i}]") for i in range(len(FACES) - 1))
    events = "EventsAndTriggersAtSlabs:\n" + every(round(2 / SLAB)) + "      - ObserveTimeStep:\n          SubfileName: TimeSteps\n          PrintTimeToTerminal: True\n          ObservePerCore: False\n" \
        + norms("Outside", "[Shell1, Shell2, Shell3, Shell4]") + shells + every(round(50 / SLAB)) + """      - ObserveFields:
          SubfileName: VolumeData
          VariablesToObserve:
            - SpacetimeMetric
            - PointwiseL2Norm(GaugeConstraint)
            - Error(SpacetimeMetric)
          InterpolateToMesh: None
          ProjectToMesh: None
          CoordinatesFloatingPointType: Double
          FloatingPointTypes: [Double]
          BlocksToObserve: All
      - ApparentHorizon
""" + f"  - Trigger:\n      Slabs:\n        Specified:\n          Values: [{round(T_END / SLAB)}]\n    Events:\n      - Completion\n\n"
    s = s[:a] + events + s[b:]
    return re.sub(r'"GhKerrSchild(\w+)"', r'"\1"', s)


for name, points, runs in (("coarse", 7, "ABC"), ("fine", 9, "ABC"), ("third", 11, "AB")):
    for run in runs:
        d = os.path.join(folder, f"{run}_{name}"); os.makedirs(d, exist_ok=True)
        open(os.path.join(d, "in.yaml"), "w").write(text(run, points))
