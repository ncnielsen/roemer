"""Machine instructions of a cubin by kind, straight-line text. usage: count.py CUBIN..."""
import subprocess, sys, collections, re, glob, os
here = os.path.dirname(os.path.abspath(__file__)); dis = here + "/dis/pkg/bin/nvdisasm"
for f in sys.argv[1:]:
    out = subprocess.run([dis, "-c", f], capture_output=True, text=True).stdout
    n = collections.Counter()
    for l in out.splitlines():
        m = re.match(r"\s+(?:/\*[0-9a-f]+\*/)?\s*(?:@!?U?P\w+\s+)?([A-Z][A-Z0-9_.]*)\b.*;", l)
        if m: n[m.group(1).split(".")[0] + (".RCP64H" if "RCP64H" in m.group(1) else ".RSQ64H" if "RSQ64H" in m.group(1) else "")] += 1
    dp = {k: v for k, v in n.items() if k in ("DADD", "DMUL", "DFMA", "DSETP", "DMNMX")}
    print(f, "total", sum(n.values()), "| double:", sum(dp.values()), dp, "| rcp", n["MUFU.RCP64H"], "rsq", n["MUFU.RSQ64H"], "| global loads", n["LDG"], "stores", n["STG"], "| stack loads", n["LDL"], "stores", n["STL"], "| calls", n["CALL"], "branches", n["BRA"])
