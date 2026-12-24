#!/usr/bin/env python3
"""Tests of judge.py and get_table.py on invented data (no number here is from the paper).   python3 test_judge.py"""
import contextlib, io, os, tempfile
import get_table, judge

HEAD = "star,omega,M,N,r99,C,light_rings\n"
BEST = {"M": 12.34, "N": 56.7, "r99": 89.1, "C": 0.14}
TABLE = "model,M,N,r99,C\nS11A222,12.34,56.7,89.1,0.14\nS33A44,1.23,4.5,6.7,0.18\n"
SECOND = {"M": 1.23, "N": 4.5, "r99": 6.7, "C": 0.18}


def line(v, rings=2, n=1):
    return f"{n},0.1,{v['M']},{v['N']},{v['r99']},{v['C']},{rings}\n"


def verdict(first=None, second=None, first_fine=None, err=False, drop=False):
    """The verdict with these file contents (coarse and fine) for the first star; the second is right."""
    with tempfile.TemporaryDirectory() as d:
        open(d + "/table.csv", "w").write(TABLE)
        coarse = first if first is not None else line(BEST)
        for dr, text in (("0.001", coarse), ("0.0005", first_fine if first_fine is not None else coarse)):
            if err:
                open(f"{d}/S11A222_{dr}.csv.err", "w").write("no star")
            elif not drop:
                open(f"{d}/S11A222_{dr}.csv", "w").write(HEAD + text)
            open(f"{d}/S33A44_{dr}.csv", "w").write(HEAD + (second or line(SECOND)))
        with contextlib.redirect_stdout(io.StringIO()):
            return judge.judge(d, d)


def main():
    n = 0

    def same(got, want, what):
        nonlocal n
        n += 1
        assert got == want, f"{what}: {got}, expected {want}"

    same(verdict(), "PASSED", "right stars")
    for q, digits in (("M", 2), ("N", 1), ("r99", 1), ("C", 2)):
        u = 10.0**-digits
        for units, want in ((0.49, "PASSED"), (-0.49, "PASSED"), (0.51, "FAILED"), (-0.51, "FAILED"), (3, "FAILED")):
            same(verdict(line({**BEST, q: BEST[q] + units * u})), want, f"{q} off by {units} units")
        moved = lambda x: line({**BEST, q: BEST[q] + x * u})
        same(verdict(moved(0.09), first_fine=moved(0)), "PASSED", f"{q}: step change 0.09")
        same(verdict(moved(0.11), first_fine=moved(0)), "UNDECIDED, so not passed", f"{q}: step change 0.11")
        same(verdict(moved(0.50), first_fine=moved(0.55)), "PASSED", f"{q}: within rounding and step error")
        same(verdict(moved(0.55), first_fine=moved(0.57)), "FAILED", f"{q}: beyond rounding and step error")
        for bad in ("nan", "inf", "", "0", "-1", "x"):
            same(verdict(line({**BEST, q: bad})), "NOT JUDGED", f"{q} = {bad!r}")
        same(verdict(second=line({**SECOND, q: SECOND[q] + 2 * u})), "FAILED", f"{q} of the second star")
    light = {"M": 0.1, "N": 0.1, "r99": 5.0, "C": 0.02}
    same(verdict(line(light, 0, 1) + line(BEST, 2, 2)), "PASSED", "a light star beside the ultracompact one")
    same(verdict(line(BEST, 0, 1) + line(light, 2, 2)), "FAILED", "the nearest mass is not chosen")
    same(verdict(line(BEST, 0)), "FAILED", "no star with light rings")
    same(verdict(line(BEST, 2, 1) + line(BEST, 2, 2)), "UNDECIDED, so not passed", "two ultracompact stars")
    same(verdict(err=True), "FAILED", "the solver refused")
    same(verdict(drop=True), "NOT JUDGED", "no file")
    same(verdict(""), "NOT JUDGED", "empty file")
    same(verdict("1,0.1,12.34\n"), "NOT JUDGED", "broken line")

    row = "   left column text   S11A222 0.11 0.222 12.34 56.7 89.1 0.14 1.23 × 10−4"
    same(get_table.rows("x\n" + row + "\nS33A44 0.33 0.44 1.23 4.5 6.7 0.18 2.34 × 10−5\n the S11A222 model"), [("S11A222", "0.11", "0.222", "12.34", "56.7", "89.1", "0.14"), ("S33A44", "0.33", "0.44", "1.23", "4.5", "6.7", "0.18")], "rows")
    try:
        get_table.rows(row.replace("0.222", "0.223"))
    except SystemExit:
        n += 1
    else:
        raise AssertionError("a misread row was accepted")
    print(f"{n} cases, all as expected")


if __name__ == "__main__":
    main()
