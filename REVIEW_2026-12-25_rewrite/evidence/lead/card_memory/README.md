# The card's memory of a star run (06_performance.md, 6.6; MEM-1, RW-27)

`memory.py` repeats the project's own formula (`solver/src/run/residency.rs`) and gives the same numbers as `roemer check` for
`verification/neutron-star-merger/runs/bns_g2_45km_n96s.toml`: 41.03 GB of buffers at the start, 57.64 GB after the stars' boxes merge. Then it
leaves out, one after the other, what nobody reads. `memory.txt` is its output. Calculated, not measured.

`star33.py` (needs the setup of `../nv`): the stage kernel of a star run with its 33 fields against the same kernel with the loops over the 22 evolved fields only;
`star33.txt` is its output.
