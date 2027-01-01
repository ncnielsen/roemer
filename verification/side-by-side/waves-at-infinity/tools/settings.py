"""The other code's shipped input file with only the changes PLAN.md names: settings.py SHIPPED.yaml T1|T2|T3|T1n|T2n RADIUS(4 digits); n = no angular filter (LISTS.md, section 7)"""
import sys

s, r, R = open(sys.argv[1]).read(), sys.argv[2], sys.argv[3]


def put(old, new):
    global s
    assert s.count(old) == 1, old
    s = s.replace(old, new)


put("BoundaryDataFilename: Tests/BondiSachsCceR0200.h5", f"BoundaryDataFilename: ../bondiR{R}.h5")
if r == "T3":
    put("MaxPartiallyFlatJ0: 5e-12", "MaxPartiallyFlatJ0: 1e-7")
    put("MaxPartiallyFlatJ2: 1e-12", "MaxPartiallyFlatJ2: 1e-9")
else:
    a, b = s.index("  InitializeJ:"), s.index("  StartTime:")
    s = s[:a] + "  InitializeJ:\n    InverseCubic:\n\n" + s[b:]
if r in ("T2", "T2n"):
    put("  LMax: 20", "  LMax: 24")
    put("FilterLMax: 18", "FilterLMax: 22")
    put("NumberOfRadialPoints: 15", "NumberOfRadialPoints: 18")
    put("Constant: 0.1 #", "Constant: 0.05 #")
if r == "T1n":
    put("FilterLMax: 18", "FilterLMax: 20")
if r == "T2n":
    put("FilterLMax: 22", "FilterLMax: 24")
print(s, end="")
