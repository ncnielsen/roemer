#!/usr/bin/env python3
"""judge.py on made-up results: python3 test_judge.py"""
import copy
import io
import tempfile
import unittest
from contextlib import redirect_stdout

import judge


def run(grid, cards, copies="direct", way="blocks", step=10.0, copying=0.006, **more):
    speed = 250.0 if copies == "direct" else 14.5
    said = [f"{cards} card(s)", "card 0 (A): 84 GB free, 77.6 µs per launch (measured)"]
    if cards == 2:
        said += [f"between cards 0 and 1: 42.0 µs delay, {speed} GB/s each way (measured)"]
        said += [judge.DIRECT] if copies == "direct" else [f"{judge.HOST}: {'the driver refused direct copies (x)' if copies == 'refused' else 'asked for'}"]
    where = dict(judge.GRIDS[grid][0])
    line = {"kind": "run" if "file" in where else "layout", **where, ("way" if "file" in where else "path"): way, "cards": cards, "copies": copies, "counted_s": step, "step_s": [step] * 3,
            "digest": "ab" + grid, "finite": True, "said": said, "memory_estimated": [6_000_000_000] * cards, "memory_driver": [6_580_000_000] * cards}
    if way == "blocks":
        line["predicted_step_s"] = 0.97 * step
        line["copying"] = {"seconds": copying, "bytes": 830_000_000, "messages": 134, "step_s": step}
    return {**line, **more}


def good():
    """Every criterion met: the stars gain 5 %."""
    lines = [{"kind": "start"}] + [{"kind": "test", "name": t, "verdict": "passed"} for t in judge.TESTS]
    lines += [{"kind": "program", "copies": "direct", "said": judge.DIRECT}, {"kind": "program", "copies": "refused", "said": judge.HOST + ": the driver refused"}]
    for g in judge.GRIDS:
        host = 10.5 if g == "stars 64" else 10.01
        lines += [run(g, 1, step=20.0), run(g, 2, "host", step=host, copying=0.06), run(g, 2, "direct")]
    lines += [run("small pair", 1, way="one", step=19.9), run("small pair", 2, "refused", copying=0.06, step=10.01), {"kind": "links", "copies": "direct", "kib_before": 0, "kib_after": 8e6}]
    return lines + [{"kind": "end", "how": "everything done"}]


def missed(lines):
    return {name for name, _, met in judge.judge(lines)[0] if not met}


class Judge(unittest.TestCase):
    def change(self, pick, **to):
        lines = copy.deepcopy(good())
        hit = [l for l in lines if pick(l)]
        self.assertTrue(hit)
        for l in hit:
            l.update(to)
        return missed(lines)

    def test_all_met(self):
        self.assertEqual(missed(good()), set())

    def test_nothing_there(self):
        self.assertEqual(missed([]), {name for name, _, _ in judge.judge(good())[0]})

    def test_each_criterion_can_be_missed(self):
        two = lambda c, g=None: lambda l: l.get("cards") == 2 and l.get("copies") == c and (g is None or all(l.get(k) == v for k, v in judge.GRIDS[g][0].items()))
        slow = [f"between cards 0 and 1: 42.0 µs delay, 14.5 GB/s each way (measured)", judge.DIRECT]
        self.assertEqual(self.change(two("direct", "large pair"), said=slow), {"A2"})
        self.assertEqual(self.change(two("direct", "large pair"), said=[]), {"A1", "A2"})
        self.assertEqual(self.change(two("direct", "universe 384"), digest="other"), {"B1"})
        self.assertEqual(self.change(two("host", "stars 64"), finite=False), {"B1"})
        self.assertEqual(self.change(two("host", "stars 64"), step_s=[1.0]), {"B1"})
        self.assertEqual(self.change(lambda l: l.get("name") == "boson_star", verdict="skipped"), {"B2"})
        self.assertEqual(self.change(two("direct", "large pair"), copying={"seconds": 0.03, "bytes": 1, "messages": 1}), {"C1"})
        self.assertEqual(self.change(two("host", "stars 64"), counted_s=10.1), {"C2"})
        self.assertEqual(self.change(two("direct", "stars 64"), counted_s=10.7), {"C2", "C3"})
        self.assertEqual(self.change(two("host", "large pair"), predicted_step_s=5.0), {"D1", "D3"})
        self.assertEqual(self.change(two("direct", "universe 384"), memory_driver=[8e9, 6e9]), {"D2"})
        self.assertEqual(self.change(two("refused"), said=[judge.DIRECT]), {"E1"})
        self.assertEqual(self.change(two("refused"), digest="other"), {"B1", "E1"})

    def test_missing_values_are_missed(self):
        for key, by in {"predicted_step_s": {"D1", "D3"}, "memory_driver": {"D2"}, "copying": {"C1"}, "said": {"A1", "A2", "E1"}, "counted_s": {"A1", "A2", "B1", "C1", "C2", "C3", "D1", "D2", "D3", "E1"}, "finite": {"B1"}}.items():
            for how in ("gone", "null", "text"):
                lines = copy.deepcopy(good())
                for l in lines:
                    if how == "gone":
                        l.pop(key, None)
                    elif key in l:
                        l[key] = None if how == "null" else {"said": [], "copying": {}, "memory_driver": []}.get(key, "?")
                if key == "said":
                    self.assertTrue({"A1", "A2", "E1"} <= missed(lines), (key, how))
                else:
                    self.assertEqual(missed(lines), by, (key, how))
        for grid in judge.GRIDS:
            for copies in ("host", "direct"):
                rest = [l for l in good() if not (l.get("cards") == 2 and l.get("copies") == copies and all(l.get(k) == v for k, v in judge.GRIDS[grid][0].items()))]
                self.assertTrue({"B1", "C3"} <= missed(rest))
        self.assertEqual(missed([l for l in good() if l.get("name") != "copies"]), {"B2"})
        self.assertEqual(missed([l for l in good() if l.get("copies") != "refused"]), {"B1", "E1"})

    def test_one_of_two_repeats_without_a_value(self):
        self.assertEqual(missed(good() + [run("large pair", 2, "direct", copying=None)]), {"C1"})

    def test_a_file_that_was_cut_off(self):
        import json
        text = "\n".join(json.dumps(l) for l in good())
        with tempfile.NamedTemporaryFile("w", suffix=".jsonl") as f:
            f.write(text + "\n" + '{"kind": "lay')
            f.flush()
            with redirect_stdout(io.StringIO()) as said:
                self.assertEqual(judge.main(f.name), 0)
            self.assertIn("| C2 |", said.getvalue())
            f.truncate(len(text) // 2)
            with redirect_stdout(io.StringIO()):
                self.assertEqual(judge.main(f.name), 1)


if __name__ == "__main__":
    unittest.main()
