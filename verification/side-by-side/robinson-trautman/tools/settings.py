"""The other code's shipped input file with only the changes PLAN.md names: settings.py SHIPPED.yaml L_MAX STEP > in.yaml"""
import re
import sys

s, L, step = open(sys.argv[1]).read(), int(sys.argv[2]), sys.argv[3]


def put(old, new, count=1):
    global s
    s, n = re.subn(old, new, s, flags=re.M)
    assert n == count, (n, old)


put(r"^  BoundaryDataFilename: .*$", "  BoundaryDataFilename: ../bondiR0015.h5")
put(r"^  InitializeJ:\n(?:    .*\n|\n)*(?=  StartTime:)", "  InitializeJ:\n    InverseCubic:\n\n")          # J = 0, which is exact here
put(r"^  StartTime: .*$", "  StartTime: 0.0")
put(r"^  EndTime: .*$", "  EndTime: 2.6")
put(r"^  LMax: 20$", f"  LMax: {L}")
put(r"^    FilterLMax: 18$", f"    FilterLMax: {L - 2}")
put(r"^  ObservationLMax: 8$", f"  ObservationLMax: {L - 2}")
put(r"^  NumberOfRadialPoints: 15$", "  NumberOfRadialPoints: 12")
put(r"^  InitialTimeStep: 0.25$", f"  InitialTimeStep: {step}")
put(r"^  InitialSlabSize: 10.0$", "  InitialSlabSize: 0.1")
put(r"^      - Constant: 0.1\b.*$", f"      - Constant: {step}")
put(r"^      - ErrorControl:\n(?:          .*\n)*", "")                    # a fixed step, so that half of it is half
put(r"^        Order: 3\b.*$", "        Order: 5")
put(r"^      GoalOrder: 3$", "      GoalOrder: 5")
print(s, end="")
