# Tracing two codes, or two runs

**In short, for the Author.** Two programs start from the same state and part. These tools say when, where, how the difference grows and, for vacuum, in which part of the equations. They were tried on Roemer against itself with planted differences: [RESULTS.md](RESULTS.md), criteria in [PLAN.md](PLAN.md). A second, blind proof passed: [RESULTS_BLIND.md](RESULTS_BLIND.md), criteria in [PLAN_BLIND.md](PLAN_BLIND.md). The reader for the Einstein Toolkit takes one-dimensional ASCII output; HDF5 is not read yet. Nothing here is part of the product.

| | |
|---|---|
| `solver/examples/trace_state.rs` | writes Roemer's states of two small runs; gives Roemer's rates for any state, split by terms |
| `tracer.py` | the first time and place, the shape, the ledgers, the term; one page |
| `test_tracer.py` | the tracer on invented series of known shape |
| `look_known_planted.py` | what was looked at after the first answer on another code |
| `prove.py`, `blind.py` | the proof of PLAN.md and the blind one of PLAN_BLIND.md |
| `read_einstein_toolkit.py`, `test_reader.py` | reads that code's one-dimensional ASCII output (a line along x, periodic); its tests |
| `name_parts.py`, `try_parts.py` | which *setting* parts two runs of another code: none, one, two; the rule in [RULE.md](RULE.md), its proofs in [PLAN_PARTS.md](PLAN_PARTS.md) and [PLAN_FORMS.md](PLAN_FORMS.md) |
| `test_name_parts.py` | the tables of the methods in time against the conditions for their order |
| `look_hidden2_forms.py` | what was looked at after the second hidden trial |
| `step_terms.py` | for a code that writes states but no rates: the effect of each term on k whole steps, for `tracer.py rates` |

## What it can do today

- **It says when and where two codes part,** how the difference grows and, for vacuum, in which part of the equations. That passed a blind proof with Roemer against itself, 31 of 31.
- **It names a cause only inside its own 5 %:** Roemer's own run with that setting must give the difference between the two runs to 5 % in the mean. Otherwise the answer is "not decided". It then lists the nearest ones, and those are not an answer.
- **In the other code: two hidden trials missed, the third met:**

| Hidden in the other code | Answer | |
|---|---|---|
| dissipation 0.0102 in place of 0.02 | not named; the value was found afterwards | missed ([RESULTS_READ_ET.md](RESULTS_READ_ET.md)) |
| time integration of order 3 in place of 4 | not decided, with the right one nearest | missed ([RESULTS_PARTS.md](RESULTS_PARTS.md)) |
| two at once: no advection of the lapse, time integration of order 2 | both named | met |

  In none did it name a wrong cause. The second was missed because "order 3" has several forms. The tool now knows the usual ones and found 49 of 49 settings hidden in our own code ([RESULTS_FORMS.md](RESULTS_FORMS.md)).
- **It may be used so for the star at rest:** to say when and where the codes part, and to list what could be behind it. A cause it names there is a lead that a run must confirm. The naming of settings and the split by terms are made for vacuum; the matter of a star is outside it. *Done:* [the star at rest](../star-at-rest/trace/RESULTS.md), with its own tools; its causes are leads.

## Use

    cargo build --release -p numerical-relativity --example trace_state
    trace_state self-test FOLDER                         # a state read back gives the evolution's own rates, to the last bit
    trace_state rates STATE FOLDER [dissipation=...]     # rates.state and one term_NAME.state for each term
    python3 tracer.py states FOLDER_A FOLDER_B           # A is the reference
    python3 tracer.py lines A.csv B.csv                  # a column t and any others, commas between
    python3 tracer.py rates FOLDER_A RATES_B.state       # two rates of the same state
    python3 prove.py target/release/examples/trace_state FOLDER

`--json FILE` after the tracer's words also writes what it found. The tracer needs numpy.

## The file

One state, one file, `NAME.state`:

1. the line `trace-state 1`;
2. a line with the length of the header in bytes;
3. the header, TOML;
4. the numbers: 64-bit floating point, lowest byte first; all fields of a point together, then the next point; z runs fastest, then y, then x.

| Header | |
|---|---|
| `kind` | `state`, or `rates` (then the numbers are the rates of change of the same fields) |
| `code`, `version` | who wrote it |
| `time` | in the units below |
| `units` | `G = c = 1`; the length that is 1 is the problem's own, the same in both runs |
| `points`, `spacing`, `first` | along x, y, z; `first` is the position of the first point |
| `boundary` | `periodic` (the last point is one spacing before the first one's image), `radiative`, or `none` (a piece cut from a larger grid) |
| `boundary_layers` | how many layers of points at each open face do not follow the equations |
| `fields` | the names, in the order of the numbers |
| `[settings]` | formulation, gauge, damping, dissipation, in the names of `trace_state rates` |
| `[ledger]` | sums over the grid, by name; may be empty |
| `term` | for one term of the rates: its name |

The fields, with \(\gamma_{ij}\) the metric of space and \(K_{ij} = -\partial_t\gamma_{ij}/2\alpha\) for no shift (so a collapsing region has \(K>0\)):

| Name | |
|---|---|
| `chi` | \(\chi = (\det\gamma)^{-1/3}\) (with \(\chi = W^2 = e^{-4\phi}\)) |
| `gt_xx` … `gt_zz` | \(\tilde\gamma_{ij} = \chi\gamma_{ij}\) |
| `K_hat` | \(\hat K = K - 2\Theta\) |
| `At_xx` … `At_zz` | \(\tilde A_{ij} = \chi(K_{ij} - \tfrac13\gamma_{ij}K)\) |
| `Theta` | \(\Theta\) of Z4c; left out by a code that has none |
| `Gamt_x`, `_y`, `_z` | \(\tilde\Gamma^i\), the evolved one |
| `alpha`, `beta_x`, `_y`, `_z` | lapse and shift \(\beta^i\) |

A code with other fields is converted by its reader, never by the tracer. The tracer compares the fields that both have and names the others.
Matter has no names here yet: only vacuum.

## The terms

The solver is not changed and gives only the whole rate. The program sets the inputs of the solver's own pointwise equations to zero, one group after the other, and takes what the rate loses: dissipation, constraint damping, advection by the shift, derivatives of the lapse, derivatives of the shift, gradient of \(\hat K\) and \(\Theta\), second derivatives of the metric (with those of \(\tilde\Gamma^i\)), first derivatives of the metric, and the rest without derivatives. The order matters: a product of two groups counts to the one that is set to zero first. The start of the chain is the solver's rate to the last bit, or the program stops; the sum of the terms is it to rounding. In the outer layers the rate is one piece, `outer_boundary`.

## What the tracer says

- **Size of a field:** its group's largest value in A: metric, gauge, curvature. For lines, each column's own.
- **First time** above 10⁻¹⁰, 10⁻⁸, 10⁻⁶, 10⁻⁴ of the size, between two saved times, with field and point.
- **Place:** one point, the outer edge, spread over the grid, a part of the grid; from the points with at least a tenth of the largest difference at the first level.
- **Shape:** jump, sudden start of a steady growth, inward from the edge with its speed (from how late each layer's course is against the outermost layer's), power of time, exponential, there from the start, or *not decided*. The law is given twice: at first, and for the whole. A power or an exponential is named only if it leaves at most half of what the other leaves. The *leading power* allows for the bend that the run's own course gives.
- **Ledgers:** means of \(\sqrt\gamma\), \(\alpha\), \(\hat K\); the constraints; how far \(\det\tilde\gamma\) is from 1 and the trace of \(\tilde A_{ij}\) from 0; in the order in which they part. (The constraints and the last two are small by themselves, so a difference in them looks large.)
- **Part:** the one term whose multiple is the difference of two rates of the same state.

## What it cannot see

- **Below rounding, or below the first level.** Differences under 10⁻¹⁰ are reported as "none above", and no law is fitted under 10⁻¹².
- **Which code is right.** It says where two differ.
- **A second, small difference beside the planted one,** except as "not decided": see [RESULTS_READ_ET.md](RESULTS_READ_ET.md), where a trace that one code removes was enough.
- **Two causes at once.** A small one under a larger one stays hidden until the larger one is taken away. If two terms differ, the part is *not decided*, though the list of factors is printed.
- **A term from the course alone.** Only the rates of one common state name a term.
- **Two states of the same space in other coordinates.** A different gauge is a difference like any other.
- **A jump** in the first five saved intervals, within four intervals after another, smaller than ten times the uneven part of the growth before it, or with uneven saved times. If saving is rare, a jump and a fast growth look alike.
- **Different grids or times.** It interpolates nothing and refuses.
- **Boxes of different spacing, matter, floors, and the speed of a front where the lapse is far from 1.** Not there or not tried.
- **Another gauge or formulation for the rates than Z4c and BSSN.** Others are given whole, but their split may not start from the right rate.
