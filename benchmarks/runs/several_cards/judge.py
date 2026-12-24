#!/usr/bin/env python3
"""The marks of PLAN.md from a folder of run.sh.

    judge.py FOLDER                    the table
    judge.py FOLDER --which-differ     a line for every large layout whose states differ (nothing: all agree)
    judge.py FOLDER --worth-going-on   exit status 1 if two cards gain less than 1.4 on the merged binary (rule 4)
"""
import json
import sys
from collections import defaultdict
from pathlib import Path

SETS = {"W0": "each card by itself", "W1": "black-hole boxes", "W2": "stars", "W3": "magnetised stars", "W4": "stars with neutrinos",
        "W5": "a periodic universe", "W6": "a boson star", "W7": "whole runs from run files", "more": "the long comparisons (no mark)"}


def lines(path):
    """The complete lines of a file that may have been cut off."""
    out = []
    for text in path.read_text().splitlines() if path.exists() else []:
        try:
            out.append(json.loads(text))
        except ValueError:
            pass
    return out


def tests(folder):
    """The last verdict on every test, by set."""
    found = defaultdict(dict)
    path = folder / "values.tsv"
    for text in path.read_text().splitlines() if path.exists() else []:
        f = text.split("\t")
        if len(f) == 6:
            found[f[0]][f[3], f[4]] = f[1]
    return found


def binaries(all_lines):
    """The runs of decomposition_speed: {(layout, merged levels): {(path, cards): line}}, the last of each."""
    out = defaultdict(dict)
    for l in all_lines:
        if l.get("kind") == "layout" and "digest" in l:
            out[l["layout"], l["merged"]][l["path"], l["cards"]] = l
    return out


def matter(all_lines):
    out = defaultdict(dict)
    for l in all_lines:
        if l.get("kind") == "run" and "digest" in l:
            out[l["file"]][l["way"], l["cards"]] = l
    return out


def differing(all_lines):
    out = []
    for name, runs in matter(all_lines).items():
        # (also between two calls of the program: the digests)
        by_steps = defaultdict(set)
        for l in runs.values():
            by_steps[len(l["step_s"])].add(l["digest"])
        if any(l.get("differ", 0) for l in runs.values()) or any(len(d) > 1 for d in by_steps.values()):
            out.append(("run", name))
    by_steps = defaultdict(set)
    for (layout, merged), runs in binaries(all_lines).items():
        for l in runs.values():
            by_steps[merged, len(l["step_s"])].add(l["digest"])
    out += [("binary", str(merged)) for (merged, _), d in by_steps.items() if len(d) > 1]
    return out


def gain(runs, cards):
    """Of blocks on so many cards against the faster way on one; None if either is missing."""
    one = [l["counted_s"] for (_, k), l in runs.items() if k == 1]
    many = runs.get(("blocks", cards))
    return min(one) / many["counted_s"] if one and many and cards > 1 else None


def table(folder):
    all_lines, found = lines(folder / "times.jsonl"), tests(folder)
    b, m = binaries(all_lines), matter(all_lines)
    out = ["| Mark | Found | |", "|---|---|---|"]

    def row(mark, what, met):
        out.append(f"| {mark} | {what} | {'not run' if met is None else 'met' if met else 'MISSED'} |")

    for s, name in [*SETS.items(), ("idle", "the cuts in 50 ms (R-e, C-g)")]:
        v = list(found[s].values())
        counts = ", ".join(f"{v.count(k)} {k}" for k in ("passed", "differs", "failed", "skipped", "time") if k in v)
        bad = [t.split("::")[-1] for (t, _), k in found[s].items() if k != "passed"]
        row(s, f"{name}: {counts or 'nothing'}" + (f" ({', '.join(bad)})" if bad else ""), None if not v or (bad and not set(v) & {"differs", "failed"}) else not bad)
    wrong, compared = differing(all_lines), sum(len(r) for r in [*b.values(), *m.values()] if len(r) > 1)
    row("W8", f"{compared} runs compared; different: {', '.join(' '.join(w) for w in wrong) or 'none'}", None if not compared else not wrong)
    last = max((k for k in b if k[0] in ("B", "tiny")), default=None)
    gains = {("T1", 4, 2.8): b.get(last, {}), ("T1", 2, 1.6): b.get(last, {}), ("T2", 4, 2.6): m.get("stars_n96", m.get("stars_tiny", {})), ("T3", 4, 3.0): m.get("universe_n384", m.get("universe_tiny", {}))}
    for (mark, cards, least), runs in gains.items():
        g = gain(runs, cards)
        ways = {p for p, k in runs if k == 1}
        note = "" if len(ways) == 2 or g is None else " (one card measured in one way only)"
        row(mark, f"{cards} cards: " + (f"{g:.2f} times, at least {least}{note}" if g else "nothing"), None if g is None else g >= least)
    large = m.get("universe_n512", {}).get(("blocks", 4))
    if large:
        said = folder / "logs" / "check_n512.log"
        ratio = max(h / e for h, e in zip(large["memory_driver"], large["memory_estimated"]))
        row("T4", f"finite: {large['finite']}; the fullest card holds {max(large['memory_driver']) / 1e9:.2f} GB, {100 * (ratio - 1):+.1f} % of the plan's (compare {said.name})", large["finite"] and ratio <= 1.02 and len(large["step_s"]) > 20)
    else:
        row("T4", "nothing", None)
    off = []
    for name, runs in [*((f"{k[0]} {k[1]} merged", r) for k, r in b.items()), *m.items()]:
        for (way, cards), l in runs.items():
            if way == "blocks" and l.get("predicted_step_s"):
                off.append((name, cards, l["predicted_step_s"] / l["counted_s"] - 1))
    bad = [o for o in off if abs(o[2]) > (0.15 if o[1] == 1 else 0.25)]
    row("T5", "; ".join(f"{n} on {k}: {100 * o:+.0f} %" for n, k, o in off) or "nothing", None if not off else not bad)
    for mark, log in (("F7", "cost_of_matter"), ("P, O", "planner")):
        path = folder / "logs" / f"{log}.log"
        text = path.read_text(errors="replace") if path.exists() else ""
        said = [l for l in text.splitlines() if "MISSED" in l or "marks missed" in l or l.startswith("RESULT")]
        ended = "test result:" in text
        row(mark, "<br>".join(said).replace("|", "/") or ("no mark missed" if ended else "nothing"), None if not ended else "test result: ok" in text)
    out += ["", "| Layout | Way | Cards | Seconds per step | ns per point and step | Gain | GB on each card |", "|---|---|---|---|---|---|---|"]
    for name, runs in [*((f"{k[0]}, {k[1]} merged", r) for k, r in sorted(b.items())), *sorted(m.items())]:
        for (way, cards), l in sorted(runs.items(), key=lambda x: (x[0][1], x[0][0])):
            ns = l.get("ns_per_point_step", 4 * l.get("ns_per_point_stage", 0))
            g = gain(runs, cards)
            out.append(f"| {name} | {way} | {cards} | {l['counted_s']:.4f} | {ns:.2f} | {f'{g:.2f}' if g else ''} | {' + '.join(f'{x / 1e9:.1f}' for x in l['memory_driver'])} |")
    failed = [l for l in all_lines if "failed" in l or "refused" in l]
    out += [""] + [f"- {l.get('file', l.get('layout'))} on {l['cards']} card(s), {l.get('way', l.get('path'))}: {l.get('failed', l.get('refused'))}" for l in failed]
    return "\n".join(out)


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    here, asked = Path(sys.argv[1]), sys.argv[2:]
    if asked == ["--which-differ"]:
        print("\n".join(" ".join(w) for w in differing(lines(here / "times.jsonl"))), end="")
    elif asked == ["--worth-going-on"]:
        b = binaries(lines(here / "times.jsonl"))
        g = gain(b[max(b)], 2) if b else None
        sys.exit(1 if g is not None and g < 1.4 else 0)
    else:
        print(table(here))
