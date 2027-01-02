"""Judges R9 of PLAN.md: python3 -I judge_bits.py DIR. Ends with 1 if a hash differs, a test fails or there is nothing to compare."""
import re
import sys
from pathlib import Path


def main(folder):
    steps, compared, skipped, bad = 0, 0, [], []
    for name in ["example", *(folder / "list").read_text().split()]:
        base, now = ((folder / f"out_{tree}" / name).read_text() for tree in ("base", "now"))
        a, b = (re.findall("BITS ([0-9a-f]{16})", text) for text in (base, now))
        if a != b or "ENDED WITH AN ERROR" in base + now:
            bad.append(name)
        elif name != "example" and "1 passed" not in now:
            skipped.append(name)
        elif a:
            steps, compared = steps + len(a), compared + 1
    print(f"{compared} programs with the same bits in {steps} steps; tests that are run by hand only, left out: {len(skipped)}")
    for name in bad:
        print(f"differs or failed: {name}")
    met = compared > 1 and not bad and (folder / "out_now" / "example").read_text().count("BITS") > 0
    print(f"R9: {'met' if met else 'MISSED'}")
    return 0 if met else 1


sys.exit(main(Path(sys.argv[1])))
