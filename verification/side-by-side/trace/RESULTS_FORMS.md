# Time integration with several forms: what came out

**In short, for the Author.** The second hidden setting was missed because "order 3" has several forms, and the other code uses another one than our tool did. The tool now knows the usual ones and can also say "another form". It found all 49 settings that we hid from it in our own code. In the other code it has not been tried on anything still hidden: that is the third trial.

25 December 2026. Criteria: [PLAN_FORMS.md](PLAN_FORMS.md). Rule: [RULE.md](RULE.md).

## 0. After the seal: the method was that of Shu and Osher

**Looked at after the answer was known; the second hidden trial stays missed.** What each method of order 3 leaves of the difference ([look_hidden2_forms.txt](look_hidden2_forms.txt); criteria 5648f2be):

| Method | mean | largest | |
|---|---|---|---|
| **Shu and Osher** | **2.7 %** | **4.5 %** | within 5 % and 10 % |
| Ralston | 24.7 % | 41.0 % | |
| Heun | 28.2 % | 47.3 % | |
| Kutta (the tool's until then) | 31.9 % | 51.9 % | |

Exactly one is within the limits, so by the plan this was the reason. That the other code has this method in its source was not looked up; it is what its numbers say.

## 1. The proof on our own plants: **passed, 49 of 49**

Tool, rule and criteria frozen in 55ce4d1c; sealed draws of the operating system, run once. Every case: [parts_forms.json](parts_forms.json). SHA-256 of the draws `04f243a7f7c2fe47847f071ba6c693d8ea48d60a6ddb2868787145a084c85d53`, of the answers `8cd4aa31342ee746ef3e9c627ba1695c91ab5d84da92017d8ee5777ff0dc8451`. **No wrong name.**

| Planted | Met | |
|---|---|---|
| nothing | 4 of 4 | |
| one setting | 8 of 8 | |
| a listed method in time | 8 of 8 | the right form each time |
| an unlisted method in time | 6 of 6 | "another form" in 4; in 2 a listed form that does the same to 7 % |
| two settings, with or without a method in time | 14 of 14 | both named in 10; one named and the other rightly hinted at in 1; one named and the other (dissipation) only said to be able to hide in 2; not decided in 1, where the smaller part is below 30 % of the larger |
| three settings | 3 of 3 | not decided in 1; two named in 2, the third hinted at in one of them and only said to be able to hide in the other |
| outside the list | 3 of 3 | not decided |
| another method of order 4 | 1 of 1 | not decided |
| time step, start | 2 of 2 | |

## What it does not show

- **The other code.** The "other code" here was Roemer made different. The third hidden trial is still to come.
- **The form beside another setting** is not claimed, only the order.
- **"Form X" means "X, or one that does the same" to 5 %.** Methods close to each other cannot be told apart.
- Another method of order 4 comes out as "not decided", not by name. Methods that use earlier steps were not tried.
- A (the run that is known) is taken to use the classical method of order 4.

**On the way.** A disk was full from about 01:26 to 01:30; a trial that ran then was thrown away unjudged and repeated. The first writing of the mixture for "another form" did not reach every method of order 3; `test_name_parts.py` found it before any trial.
