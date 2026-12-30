"""The other code's input files for ../PLAN.md, made from its own example: inputs.py GaugeWave1D.yaml FOLDER [T_END]"""
import os
import sys

EVERY = 10                                               # crossing times between two outputs, as ours


def swap(s, old, new):
    assert s.count(old) == 1, (s.count(old), old)
    return s.replace(old, new)


def text(example, points, A, rho, t_end):
    """8 rho elements of `points` points on one wavelength; the step of ours, 1/(200 rho)."""
    per = 200 * rho
    s = "Executable: EvolveGhNoBlackHole1D\n" + example[example.index("\n---\n"):]
    s = swap(s, "InitialTimeStep: &initial_time_step 0.002", f"InitialTimeStep: &initial_time_step {1 / per!r}")
    s = swap(s, "    AdamsBashforth:\n      Order: 3\n", "    ClassicalRungeKutta4:\n")
    s = swap(s, "GoalOrder: 3", "GoalOrder: 4")
    s = swap(s, "    Amplitude: 0.5\n    Wavelength: 6.283185307179586\n", f"    Amplitude: {A}\n    Wavelength: 1.0\n")
    a, b = s.index("  RotatedIntervals:"), s.index("EvolutionSystem:")
    s = s[:a] + f"""  Interval:
    LowerBound: [0.0]
    UpperBound: [1.0]
    Distribution: [Linear]
    InitialRefinement: [{3 + rho.bit_length() - 1}]
    InitialGridPoints: [{points}]
    TimeDependence: None
    BoundaryConditions: [Periodic]

""" + s[b:]
    s = swap(s, "    GaugeCondition:\n      AnalyticChristoffel:\n        AnalyticPrescription: *InitialData\n", "    GaugeCondition: Harmonic\n")
    a, b = s.index("EventsAndTriggersAtSlabs:"), s.index("EventsAndTriggersAtSteps:")
    norms = "".join(f"            - Name: {n}\n              NormType: {t}\n              Components: {c}\n" for n, t, c in (
        ("Error(SpacetimeMetric)", "Max", "Individual"), ("Error(SpacetimeMetric)", "Min", "Individual"),
        ("PointwiseL2Norm(GaugeConstraint)", "L2Norm", "Sum"), ("PointwiseL2Norm(ThreeIndexConstraint)", "L2Norm", "Sum")))
    s = s[:a] + f"""EventsAndTriggersAtSlabs:
  - Trigger:
      Slabs:
        EvenlySpaced:
          Interval: {EVERY * per if t_end >= EVERY else per}
          Offset: 0
    Events:
      - ObserveNorms:
          SubfileName: Errors
          TensorsToObserve:
{norms}          BlocksToObserve: All
          ReductionScope: WholeDomain
  - Trigger:
      Slabs:
        Specified:
          Values: [{t_end * per}]
    Events:
      - Completion

""" + s[b:]
    return s


if __name__ == "__main__":
    example, folder = open(sys.argv[1]).read(), sys.argv[2]
    t_end = int(sys.argv[3]) if len(sys.argv) > 3 else 1000
    for points in (4, 6):
        for A in ("0.01", "0.1"):
            for rho in (1, 2, 4):
                d = os.path.join(folder, f"p{points}_a{A}_rho{rho}")
                os.makedirs(d, exist_ok=True)
                open(os.path.join(d, "in.yaml"), "w").write(text(example, points, A, rho, t_end))
