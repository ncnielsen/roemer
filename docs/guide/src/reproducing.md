# Reproducing the study

A result you can't reproduce isn't worth much, so the study "Can spacetime be pumped?" is set up for you to
rerun. Every run of it is a run file in the repository, under `studies/spacetime-pumping/runs/phase_d/`. Its
results and write-ups are in `studies/spacetime-pumping/results/phase_d/`, and the `README.md` there records
each finding with the runs behind it. To rerun one group of runs yourself:

```sh
git clone https://github.com/ncnielsen/roemer && cd tensor
cargo build --release -p roemer --features pump   # the study's run files (format 1)
./target/release/roemer check studies/spacetime-pumping/runs/phase_d/r05_*.toml
./target/release/roemer run --out my_results studies/spacetime-pumping/runs/phase_d/r05_*.toml
```

## The ladder analysis

Once the runs are done, you'll want to compare them the way the study did.
`studies/spacetime-pumping/tools/phase_d_ladder.py` (Python, standard library only) compares the runs of a
strength ladder with their linear partner:
- the radiation, as departures from linear theory;
- the storage of angular momentum in spacetime, during and after pumping;
- the growth per turn.

```sh
python3 -I studies/spacetime-pumping/tools/phase_d_ladder.py my_results/ r05_eps r05_linear      # storage S
python3 -I studies/spacetime-pumping/tools/phase_d_ladder.py my_results/ r05k_eps r05_linear SV  # Killing-defect storage
```

## Bit-for-bit reproduction

If you want exactly the same numbers, not just the same physics, here's what to know. The CPU code gives
identical numbers on any machine when run with one thread (`RAYON_NUM_THREADS=1`). With more threads,
parallel sums change the last digits of a few CPU-computed columns. The GPU results do not depend on the
thread count. Each result's `.provenance.txt` names the commit it was produced with.

The results published on the website were produced with the code tagged
`phase-d-production` and, from release 0.1, with the tagged releases.
