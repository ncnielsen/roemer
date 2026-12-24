#!/usr/bin/env python3
"""Copies Table I of arXiv:2504.17775v2 into reference/ without showing a digit of it.   python3 get_table.py PAPER.pdf

inputs.csv: model, sigma0, A (what run.sh may read).  table.csv: M, N, r99, C as printed (what only judge.py reads).
The file must be the one of the plan (SHA-256); needs pdftotext. Refuses to work before the criteria are committed. Prints only the shape of the rows."""
import hashlib, os, re, subprocess, sys

SHA = "d29882bc7fec9b92ccc71a04716db16edc7d6563adfa83d3ac688feee3fa8baa"
HERE = os.path.dirname(os.path.abspath(__file__))
CRITERIA = ["PLAN.md", "judge.py", "test_judge.py", "run.sh", "get_table.py", "../../solver"]
ROW = re.compile(r"(S\d\dA\d+)\s+(\d\.\d+)\s+(\d\.\d+)\s+(\d+\.\d+)\s+(\d+\.\d+)\s+(\d+\.\d+)\s+(\d\.\d+)\s+\d\.\d+\s*×")


def rows(text):
    """The rows of the table; each must have a name that repeats its sigma0 and central amplitude, else the columns were misread."""
    found = [m.groups() for m in map(ROW.search, text.splitlines()) if m]
    for name, s, a, *_ in found:
        if name != "S" + s.replace("0.", "", 1) + "A" + a.replace("0.", "", 1):
            raise SystemExit("a row's name does not repeat its sigma0 and A: columns misread, or another naming; nothing written")
    return found


def main():
    pdf = sys.argv[1]
    git = lambda *a: subprocess.run(["git", "-C", HERE, *a], capture_output=True, text=True, check=True).stdout
    if git("status", "--porcelain", "--", *CRITERIA) or not git("ls-files", "--", "PLAN.md"):
        raise SystemExit("the criteria are not committed: nothing is read")
    if hashlib.sha256(open(pdf, "rb").read()).hexdigest() != SHA:
        raise SystemExit("not the file of the plan")
    found = rows(subprocess.run(["pdftotext", "-layout", pdf, "-"], capture_output=True, text=True, check=True).stdout)
    if len(found) != 2 or len({r[0] for r in found}) != 2:
        raise SystemExit(f"{len(found)} rows found, 2 expected; nothing written")
    os.makedirs(os.path.join(HERE, "reference"), exist_ok=True)
    for file, head, pick in (("inputs.csv", "model,sigma0,A", slice(0, 3)), ("table.csv", "model,M,N,r99,C", None)):
        with open(os.path.join(HERE, "reference", file), "w") as f:
            f.write(head + "\n")
            for r in found:
                f.write(",".join(r[pick] if pick else (r[0], *r[3:])) + "\n")
    for r in found:
        print("copied a row of the form", " ".join(re.sub(r"\d", "#", x) for x in r))


if __name__ == "__main__":
    main()
