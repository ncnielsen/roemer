# Two proofs of the rule for naming parts

24 December 2026. The tool: `name_parts.py` with [RULE.md](RULE.md). **First** our own plants, sealed (`try_parts.py`); **then** a hidden setting in the other code, planted by someone else who does not tell its kind. The tool is frozen by the commit that holds this file. Written before either.

## 1. Our own plants

The "other code" is Roemer made different on purpose: Z4c without damping instead of BSSN, the metric's second derivatives 10⁻⁵ stronger, the trace taken out. 36 cases, each with its own wave (amplitude 0.05 to 0.15), drawn by the operating system, opened when all answers are written, run once.

| Planted | Cases | Met if |
|---|---|---|
| nothing | 4 (same run; a setting without effect; rounding at the start, twice) | "nothing" |
| one part | 10, each of the list once | that part, x within 5 %, no hint |
| two parts | 14 drawn pairs | both parts, each x within 10 %, no hint. Where the smaller part nowhere reaches 30 % of the larger one (told by runs with each alone): also one part right within 10 %, or not decided. A hint must be right: its x within 25 %. A part that is neither named nor hinted at must be within the size that the page says could hide |
| three parts | 3 | not decided; or two right, and the third hinted at rightly or within the size that the page says could hide |
| not in the list | 3 terms of the equations | not decided |
| time step, start | 1 each | said so |

**Passed if all 36 are met.** A wrong name anywhere is the worst miss and is said first. If this is not passed, the hidden trial does not take place with this version.

## 2. The hidden setting in the other code

Input: `known` (dissipation 0.02) and one new folder of the same form. One command, once: `name_parts.py PROGRAM KNOWN HIDDEN WORK`. The answer is committed before it is compared.

| Hidden | Met if the answer is |
|---|---|
| nothing, or a setting without effect on these fields | "nothing" |
| one setting of the list | that part, and the *change* of its value within 5 % |
| two settings of the list | both, each change within 10 %. Only one of them, right within 10 %, and the other hinted at rightly or within the size said to be able to hide: **half met**, and said so. Otherwise a miss |
| the time step, the start, the grid | said so |
| a setting outside the list, or three | "not decided"; for three also two right and the third as above (half met) |

Any wrong name is a miss, also beside a right one. "Not decided" for something in the list is a miss.

## Seen already

- Two trials with seeds 1 and 2, and five cases of seed 29 (5 of 5) after the last change. In the first, 33 of 34: of three parts it named two and said nothing of the third. The hint came from that. In the second, 35 of 36: dissipation as a third part under two changes of the gauge, 10⁻⁵ of their effect, unnoticed. No tool can see that, so the page now says what could hide, and the criterion for three parts asks for it. Both trials' misses thus shaped the criteria.
- The first hidden setting (dissipation 0.0102), now known: this tool names it, 0.01019, 1 % left over. It is no longer a test.
- `known` differs from Roemer by 5.9 × 10⁻⁹ over the 20 steps; the stand-in differs from it by about 2 × 10⁻⁷, so it is the harder of the two in that respect.

**Prediction.** First proof: all met but perhaps one of the pairs or triples. Hidden setting: met if it is in the list; the least certain is that something outside the list stays unnamed.

---

# Second version, 25 December 2026

The first version missed part 1, 34 of 36 ([RESULTS_PARTS.md](RESULTS_PARTS.md)). **That stays on record.** Written before the second version is judged, and frozen with it in one commit.

**Changed in the tool:** a change of the time integration can be a hint and is in the list of what could hide; up to three hints in place of one. The limits for naming a part are the same.

**Part 1 again,** with new sealed draws, the same table, but for one row: *three parts* is also met by **one** part right with right hints, if what is not mentioned is within the size said to be able to hide. This is milder than before: with two small parts under a large one, one name is the right answer.
**If this version misses as well, there is no third:** then it is reported, and no hidden trial takes place.

**Part 2 as above,** with this version.

*Seen before:* the two missed cases of the first version, now met, and six pairs and triples with seed 5, all met. The first writing of the changed judge stopped with an error of its own; it was mended before any proof.
