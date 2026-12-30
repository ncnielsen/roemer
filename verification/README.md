# Verification

Reproductions of published papers with Roemer, the numerical-relativity software: each checks the software
against what established codes found, with its own run files, results, analysis tools and documents, kept apart
from the software. On the website: Verification
([black holes](https://numericalsolution.com/verification/black-holes.html),
[neutron stars](https://numericalsolution.com/verification/neutron-stars.html),
[cosmology](https://numericalsolution.com/verification/cosmology.html)).

| Reproduction | Folder | Question | Status |
|---|---|---|---|
| Unstable neutron star | [`unstable-star-collapse/`](unstable-star-collapse/) | How does an unstable star migrate or collapse to a black hole? | Judged 23 Dec 2026: the collapse meets both marks, the migration misses six of seven ([`soft-checks/`](soft-checks/), check 6): failed |
| Orbiting black-hole binary | [`orbiting-binary/`](orbiting-binary/) | Does the software reproduce an equal-mass binary's merger, remnant and waveform? | Against the catalogue in progress: mass and spin are inside, the waveform only at order 1 of the extrapolation (check 2, D89). The waveform at null infinity in progress: every criterion met, but one was changed after a first miss (D98). Against the paper: merger time (narrowly) and final angular momentum passed (check 3); the energy and angular momentum extrapolated to infinity failed (check 8) |
| Binary neutron-star merger | [`neutron-star-merger/`](neutron-star-merger/) | Does the software reproduce what established codes find for a standard equal-mass binary: merger time, waveform, the remnant's collapse? | Judged 23 Dec 2026: merger time, frequency and convergence failed, the amplitude passed (check 7) |
| A magnetised merger with neutrinos | [`frontier-bns/`](frontier-bns/) | Does the software reproduce Wen et al. 2026 (model 0000: APRLDP table, FUKA data, GRMHD, M1 neutrinos): merger time, f₂, field amplification, neutrino luminosities, outflow? (0.10's release gate) | One check, failed: two of five criteria (late merger; growth and size of the magnetic energy), in the coarse run and in a rerun with the paper's peak field; a finer grid, run for the merger's time only, still misses narrowly (D99). See its README |
| Scalar-induced gravitational waves | [`scalar-induced-gw/`](scalar-induced-gw/) | Does the software reproduce the gravitational waves that density waves make in the early universe? | In progress: one of two comparisons missed the first criterion; two new runs meet a new one, set with the first results known (D90) |
| Boson and Proca stars; gauge waves and Gowdy | [`blind-checks-0.15/`](blind-checks-0.15/) | Do nine checks hold on cases that nobody here had computed? | Judged 24 Dec 2026: three passed, six failed |
| Boson and Proca stars, once more | [`blind-stars-0.16/`](blind-stars-0.16/) | Do the repaired star solvers agree with six papers never compared before? | Judged 27 Dec 2026: three checks, all failed; 25 of 28 Proca stars of one paper agree |

How far away the outer edge has to be, measured by our own runs and not a reproduction, is in [`outer-distance/`](outer-distance/): a rule for a star's central density, holes and waves still open.

Original research is in [`../research/`](../research/).

## Layout of a reproduction

```
verification/<name>/
  README.md        the paper, the question, where everything is, how to reproduce
  runs/            run files and queue scripts
  results/         data and write-ups (README.md per phase)
  tools/           analysis scripts
  data_recipe/     how to make external input data, where needed
```

## Adding a reproduction

1. Create `verification/<name>/` with the layout above. Look up the paper's parameters in the paper itself.
2. Put user-facing material on the website under Verification, on the subpage of its area, from its
   start, whatever its status (D39).
3. At least one visualisation where it makes sense (D40); if none does, say why in the README.
4. A reproduction never changes the software's behaviour: software changes go through the software's tests
   and the regression gate of computational equivalence.

Software-level benchmarks (standard testbeds, black-hole tests) are in [`../benchmarks/`](../benchmarks/).
