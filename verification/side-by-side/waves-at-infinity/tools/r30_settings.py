"""The other code's shipped input file for ../PLAN_r30.md: r30_settings.py SHIPPED.yaml RUN RADIUS(4 digits) > in.yaml          RUN: base, angular, radial, step"""
import re
import sys

RUNS = {"base": (24, 15, "0.1"), "angular": (28, 15, "0.1"), "radial": (24, 20, "0.1"), "step": (24, 15, "0.05")}        # l_max (filter 2 lower), radial points, step
s, (L, radial, step), R = open(sys.argv[1]).read(), RUNS[sys.argv[2]], sys.argv[3]


def put(old, new):
    global s
    s, n = re.subn(old, new, s, flags=re.M)
    assert n == 1, (n, old)


put(r"^  BoundaryDataFilename: .*$", f"  BoundaryDataFilename: ../bondiR{R}.h5")
put(r"^  InitializeJ:\n(?:    .*\n|\n)*(?=  StartTime:)", "  InitializeJ:\n    InverseCubic:\n\n")
put(r"^  LMax: 20$", f"  LMax: {L}")
put(r"^    FilterLMax: 18$", f"    FilterLMax: {L - 2}")
put(r"^  NumberOfRadialPoints: 15$", f"  NumberOfRadialPoints: {radial}")
put(r"^  InitialTimeStep: 0.25$", f"  InitialTimeStep: {step}")
put(r"^  InitialSlabSize: 10.0$", "  InitialSlabSize: 1.0")
put(r"^      - Constant: 0.1\b.*$", f"      - Constant: {step}")
put(r"^      - ErrorControl:\n(?:          .*\n)*", "")
put(r"^EventsAndTriggersAtSteps:$", """  - Trigger:
      Slabs:
        EvenlySpaced:
          Offset: 0
          Interval: 2
    Events:
      - ObserveFields:
          SubgroupName: "CceVolumeData"
          VariablesToObserve: [OneMinusY, InertialRetardedTime, J, BondiBeta, Q, U, W, H]

EventsAndTriggersAtSteps:""")
print(s, end="")
