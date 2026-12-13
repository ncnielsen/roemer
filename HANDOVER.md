# Handover

State of 13 December 2026, morning, written by Claude Opus 5.5 for whichever session or account continues.
Where this file and the code disagree, the code wins; say so to the user. The previous handover (the
spacetime-pumping study, 10 Dec) is `context_ai_assisted_development/08_documentation/handover_2026-12-10.md`.

## Start here

1. Read the memory index (`~/.claude/projects/-home-ncn-git-tensor/memory/MEMORY.md`, loaded automatically in
   this project directory): machines, the user's decisions, strategy, saved study ideas. Private machine details
   live only there, never in this public repository.
2. Read `context_ai_assisted_development/08_documentation/roadmap_progress.md`: the rules at the top, every item,
   and the dated log at the bottom (newest first). The "roadmap loop" prompt continues from the first open item.
3. Check `context_ai_assisted_development/09_literature/`: if a digest is newer than the last entry of
   `triage.md`, triage it (adopt / watch / skip) and present the adopt proposals to the user.

## Working rules (the user's)

- After each step: tick it, log line, commit and push **both** repositories (this one and the website,
  `/home/ncn/git/NumericalSolutionWWW`, deployed only with `./deploy.sh`; never edit inside `<!-- gen:… -->`).
- Ask before publishing to crates.io; ask before renting cloud GPUs (state card and price); ask before posting
  publicly under the user's name.
- Bit-for-bit: GPU results must equal the processor's (fmad off, same operation order, device functions
  inlined: AMD overflows its stack otherwise). New GPU code comes with a test comparing every value.
- Public texts never name other codes as targets ("parity" is pursued through individual roadmap items).
- Keep status messages short; the user often reads on a phone.

## Where things stand

**Releases on crates.io:** 0.5.0 (13 Dec; six crates: numerical-relativity, -tensor, -gpu, -pump, nr-run, nr-farm).
Next: 0.6 (orbiting binaries; see the preliminary version plan in the roadmap file, which pairs each version
with studies).

**Study 2, collapse and migration of an unstable neutron star** (`studies/unstable-star-collapse/`, results in
`results/README.md`, website pages studies/unstable-star-collapse/ with Overview, Results, Log): migration done in
boxes of half-width 12 and 24 (period ≈ 130, 11% of the matter leaves the larger box); collapse triggered by an
inward velocity kick (threshold between 0.003 and 0.006; horizon mass 0.6% above the star's). Pressure cuts at
fixed metric migrate (compact star). Next: the collapse at spacing 0.125 (193³, box 12), comparison with the
literature; the migration's resolution study needs fluids with refinement (5f).

**GPU survey:** 32 models tested, all bit for bit (`benchmarks/results/gpu_devices/`, website device table from
`gpu/devices.json`). Untested: RTX A6000, RTX PRO 5000 Blackwell, GeForce 3080 Ti / 3090 Ti / 4070 Ti / 4080, B300.
RunPod (`runpod` plugin) has no pods running; about $7 left.

**Community:** GitHub Discussions on the repository (categories, 5 opening posts), giscus comments on the website,
Community page. Outreach to the wider community only after several studies across categories (memory).

**Roadmap:** extended today with every gap to the established codes and to recent papers (2i–2o, 5c–5l, 7a–7j);
the weekly literature watch runs from the user's crontab (Mondays 07:13).

**Production (spacetime-pumping study, phase D)** runs on the GPU machine from the frozen tag
`phase-d-production`; never sync main into it (main goes to `git/tensor-main` there).
