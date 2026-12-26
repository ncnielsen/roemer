"""Keep one kernel of a PTX file (and everything that is not a kernel). usage: only.py IN.ptx KERNEL OUT.ptx"""
import re, sys
t = open(sys.argv[1]).read(); keep = sys.argv[2]
head = t[:t.index(".visible .entry")] if ".visible .entry" in t else t
parts = re.split(r"(?=^\.visible \.entry )|(?=^// \t?\.globl)", t[len(head):], flags=re.M)
sel = [p for p in parts if re.match(r"\.visible \.entry " + keep + r"\b", p)]
assert len(sel) == 1, [p[:60] for p in parts][:50]
open(sys.argv[3], "w").write(head + sel[0]); print(len(sel[0]), "bytes")
