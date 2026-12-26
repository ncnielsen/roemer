import sys
sys.path.insert(0, "<SCRATCH>/areas/spacetime/py"); sys.path.insert(0, "<SCRATCH>/areas/spacetime/check")
import phys
phys.ZDAMP = float(sys.argv.pop(2))
src = open("<SCRATCH>/areas/spacetime/check/compare.py").read()
exec(compile(src, "compare.py", "exec"))
