#!/usr/bin/env python3
"""The criteria of PLAN.md applied to the results of run.sh.

    judge.py results.jsonl       prints the table; exit status 0 if every criterion is met, else 1

What is not in the file counts as missed.
"""
import json
import re
import sys

# grid: its lines in the results, and by how much direct copies must shorten its copies (C1; None: no criterion)
GRIDS = {"small pair": ({"layout": "R1", "merged": 0}, 2.0), "large pair": ({"layout": "B", "merged": 0}, 4.0),
         "universe 384": ({"file": "universe_n384"}, 4.0), "stars 64": ({"file": "stars_n64"}, None)}
PREDICTED = ("small pair", "large pair", "universe 384")   # the planner knows no time for stars
TESTS = ("copies", "moving_boxes", "boson_star")
DIRECT_GB_S, HOST_GB_S = 50.0, 32.0
GAIN, LOSS = 0.02, 0.01
TIME_OFF = {1: 0.15, 2: 0.25}
MEMORY_SHARE, MEMORY_FIXED = 0.02, 0.7e9
GAIN_OFF = 0.02
DIRECT = "cards 0 and 1 copy directly to each other"
HOST = "copies between cards 0 and 1 go through the processor's memory"


def read(path):
    """The complete lines of a file that may have been cut off."""
    out = []
    with open(path, encoding="utf-8", errors="replace") as f:
        for text in f:
            try:
                line = json.loads(text)
            except ValueError:
                continue
            if isinstance(line, dict):
                out.append(line)
    return out


def number(x):
    return x if isinstance(x, (int, float)) and not isinstance(x, bool) and x == x and x > 0 else None


def runs(lines, grid, cards, copies=None, way="blocks"):
    """The finished runs of a grid."""
    want = GRIDS[grid][0]
    return [l for l in lines if l.get("kind") in ("layout", "run") and all(l.get(k) == v for k, v in want.items()) and l.get("cards") == cards
            and l.get("way", l.get("path")) == way and (copies is None or l.get("copies") == copies) and l.get("digest") and number(l.get("counted_s"))]


def mean(values):
    """None if there is none, or if one is missing."""
    values = list(values)
    return sum(values) / len(values) if values and all(v is not None for v in values) else None


def seconds(some):
    return mean(number(l["counted_s"]) for l in some)


def copying(some):
    return mean(number((l.get("copying") or {}).get("seconds")) for l in some)


def link(line):
    """GB/s each way between the cards, as the run said."""
    for said in line.get("said") or []:
        if m := re.match(r"between cards 0 and 1: .*?([0-9.]+(?:e[+-]?\d+)?) GB/s each way", said):
            return float(m.group(1))
    return None


def says(line, what):
    return any(what in s for s in line.get("said") or [])


def judge(lines):
    """[(criterion, what was found, met)], and the lines of the second table."""
    out = []
    two = {(g, c): runs(lines, g, 2, c) for g in GRIDS for c in ("host", "direct", "refused")}
    show = lambda x, form: "missing" if x is None else format(x, form)

    # A: are direct copies used?
    direct = [l for g in GRIDS for l in two[g, "direct"]]
    program = {l.get("copies"): str(l.get("said", "")) for l in lines if l.get("kind") == "program"}
    absent = [g for g in GRIDS if not two[g, "direct"]]
    said = sum(says(l, DIRECT) for l in direct)
    out.append(("A1", f"{said} of {len(direct)} runs say that the cards copy directly; roemer: {program.get('direct', 'missing')}" + (f"; missing: {', '.join(absent)}" if absent else ""),
                bool(direct) and said == len(direct) and not absent and DIRECT in program.get("direct", "")))
    speeds = [link(l) for l in direct]
    known = [s for s in speeds if s is not None]
    out.append(("A2", f"direct: {show(min(known, default=None), '.1f')} to {show(max(known, default=None), '.1f')} GB/s each way", bool(speeds) and len(known) == len(speeds) and not absent and min(known) >= DIRECT_GB_S))

    # B: the same values?
    parts, good = [], True
    for g in GRIDS:
        need = {"one card": runs(lines, g, 1), "host": two[g, "host"], "direct": two[g, "direct"]}
        if g == "small pair":
            need |= {"one card's own way": runs(lines, g, 1, way="one"), "refused": two[g, "refused"]}
        gone = [k for k, v in need.items() if not v]
        every = [l for v in need.values() for l in v]
        digests = {l["digest"] for l in every}
        steps = {len(l.get("step_s") or []) for l in every}
        same = len(digests) == 1 and len(steps) == 1 and all(l.get("finite") is True for l in every)
        parts.append(f"{g}: {len(every)} runs, " + ("the same" if same else "nothing" if not every else "DIFFERENT, or not finite, or not the same steps") + (f", missing: {', '.join(gone)}" if gone else ""))
        good &= same and not gone
    out.append(("B1", "; ".join(parts), good))
    verdicts = {l.get("name"): l.get("verdict") for l in lines if l.get("kind") == "test"}
    out.append(("B2", ", ".join(f"{t}: {verdicts.get(t, 'missing')}" for t in TESTS), all(verdicts.get(t) == "passed" for t in TESTS)))

    # C: how much faster?
    parts, good, gains, wins, slower = [], True, {}, [], []
    for g, (_, least) in GRIDS.items():
        h, d = copying(two[g, "host"]), copying(two[g, "direct"])
        ratio = h / d if h and d else None
        parts.append(f"{g} {show(ratio, '.1f')}" + (f" (at least {least:g})" if least else " (no criterion)"))
        good &= least is None or (ratio is not None and ratio >= least)
        h, d = two[g, "host"], two[g, "direct"]
        gains[g] = 1 - seconds(d) / seconds(h) if h and d else None
        if gains[g] is not None and gains[g] >= GAIN and max(l["counted_s"] for l in d) < min(l["counted_s"] for l in h):
            wins.append(g)
        if gains[g] is None or gains[g] < -LOSS:
            slower.append(g)
    out.append(("C1", "copies shorter by a factor of: " + ", ".join(parts), good))
    saved = ", ".join(f"{g} {show(None if v is None else 100 * v, '+.2f')} %" for g, v in gains.items())
    out.append(("C2", f"time saved per step: {saved}; an improvement for: {', '.join(wins) or 'none'}", bool(wins)))
    out.append(("C3", f"slower by more than {100 * LOSS:g} %, or missing: {', '.join(slower) or 'none'}", not slower))

    # D: the planner
    parts, good, memory, held = [], True, [], True
    for g in PREDICTED:
        for cards, copies in ((1, None), (2, "host"), (2, "direct")):
            some, name = runs(lines, g, cards, copies), f"{g}, {cards} card{'s, ' + copies if copies else ''}"
            say, took = mean(number(l.get("predicted_step_s")) for l in some), seconds(some)
            off = say / took - 1 if say and took else None
            parts.append(f"{name}: {show(None if off is None else 100 * off, '+.0f')} %")
            good &= off is not None and abs(off) <= TIME_OFF[cards]
            over, fits = [], bool(some)
            for l in some:
                e, m = l.get("memory_estimated") or [], l.get("memory_driver") or []
                whole = len(e) == len(m) == cards and all(number(x) for x in [*e, *m])
                fits &= whole and all(b <= a * (1 + MEMORY_SHARE) + MEMORY_FIXED for a, b in zip(e, m))
                over += [(b - a) / 1e9 for a, b in zip(e, m)] if whole else []
            memory.append(f"{name}: {show(max(over, default=None), '+.2f')} GB")
            held &= fits
    out.append(("D1", "time said against measured: " + "; ".join(parts), good))
    out.append(("D2", "memory beyond what was said, the fullest card: " + "; ".join(memory), held))
    parts, good = [], True
    for g in PREDICTED:
        h, d = (mean(number(l.get("predicted_step_s")) for l in two[g, c]) for c in ("host", "direct"))
        say = 1 - d / h if h and d else None
        parts.append(f"{g}: {show(None if say is None else 100 * say, '+.2f')} % said, {show(None if gains[g] is None else 100 * gains[g], '+.2f')} % measured")
        good &= say is not None and gains[g] is not None and abs(say - gains[g]) <= GAIN_OFF
    out.append(("D3", "time saved by direct copies: " + "; ".join(parts), good))

    # E: refused
    some = two["small pair", "refused"]
    host = {l["digest"] for l in runs(lines, "small pair", 1)}
    speeds = [link(l) for l in some]
    met = bool(some) and all(says(l, HOST) and says(l, "refused") and not says(l, DIRECT) for l in some) and {l["digest"] for l in some} == host
    met &= all(s is not None and s <= HOST_GB_S for s in speeds) and HOST in program.get("refused", "")
    out.append(("E1", f"{len(some)} run(s) after a refusal; roemer: {program.get('refused', 'missing')}; {', '.join(show(s, '.1f') for s in speeds) or 'missing'} GB/s", met))

    more = ["| Grid | Copies | Runs | Seconds per step | Copies, each waited for | Share of a step | GB copied per step | Messages | GB/s said |", "|---|---|---|---|---|---|---|---|---|"]
    for g in GRIDS:
        for cards, way, copies in ((1, "one", None), (1, "blocks", None), (2, "blocks", "host"), (2, "blocks", "direct"), (2, "blocks", "refused")):
            some = runs(lines, g, cards, copies, way)
            if not some:
                continue
            s, c = seconds(some), copying(some)
            last = some[-1].get("copying") or {}
            name = copies or ("one card, its own way" if way == "one" else "one card, blocks")
            spread = f" ({min(l['counted_s'] for l in some):.4f} to {max(l['counted_s'] for l in some):.4f})" if len(some) > 1 else ""
            cells = [g, name, str(len(some)), f"{s:.4f}{spread}"]
            cells += [show(c, ".4f"), show(None if c is None else 100 * c / s, ".1f") + " %", show(None if c is None else last.get("bytes", 0) / 1e9, ".3f"), str(last.get("messages", "missing")), show(link(some[-1]), ".1f")] if cards == 2 else [""] * 5
            more.append("| " + " | ".join(cells) + " |")
    for l in lines:
        if l.get("kind") == "links":
            a, b = l.get("kib_before"), l.get("kib_after")
            more.append(f"\nThe links between the cards counted {(b - a) * 1024 / 1e9:.2f} GB, both ways and all links, in a run of the large pair with copies: {l.get('copies')}." if isinstance(a, (int, float)) and isinstance(b, (int, float)) else f"\nThe links' own count was not readable ({l.get('copies')}).")
    bad = [l for l in lines if l.get("kind") == "step" and l.get("exit") != 0]
    end = [l.get("how") for l in lines if l.get("kind") == "end"]
    more.append("\nThe script: " + (end[-1] if end else "did not come to its end") + "".join(f"; {l.get('name')} ended with {l.get('exit')}" for l in bad))
    return out, more


def main(path):
    found, more = judge(read(path))
    print("| Criterion | Found | |\n|---|---|---|")
    for name, what, met in found:
        print(f"| {name} | {what.replace('|', '/')} | {'met' if met else '**missed**'} |")
    print("\n" + "\n".join(more))
    return 0 if all(met for _, _, met in found) else 1


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    sys.exit(main(sys.argv[1]))
