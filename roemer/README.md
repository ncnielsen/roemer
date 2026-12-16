<p align="center"><img src="https://numericalsolution.com/img/roemer/roemer-lockup.svg" alt="Roemer" width="420"></p>

# roemer

**Roemer** is open-source numerical relativity in Rust: black holes, neutron stars and gravitational waves, on the
processor or on NVIDIA and AMD graphics cards, every GPU result verified to the last bit. Website and guide:
<https://numericalsolution.com>; source: <https://github.com/ncnielsen/roemer>.

This crate is the program `roemer`, which runs, checks and converts TOML run files (resumable queues, one HDF5
output per run):

```sh
cargo install roemer                    # the program
cargo install roemer --features pump    # with the spacetime-pumping study as an extension (run files of format 1)
roemer extensions                       # the extensions built in
roemer check run.toml
roemer run --out results run.toml
roemer cluster run 120                  # runs on several machines over SSH (until 0.9: nr-farm)
```

Until 0.9 the program was called `nr-run` and the cluster was the run farm `nr-farm`; the commands and flags are
the same (`nr-farm status` is now `roemer cluster status`). Study plugins are now extensions: they add to Roemer
without changing it, compiled in as cargo features (`nr-run plugins` is now `roemer extensions`).

It is also a facade under the software's name: it re-exports the core crate
[`numerical-relativity`](https://crates.io/crates/numerical-relativity) unchanged, with the same version, and the
program's library is `roemer::cli`. For the bare library, without the program, the cluster (crate
`numerical-relativity-cluster`) and the GPU crate:

```toml
roemer = { version = "0.8", default-features = false }
```

The name honours Ole Rømer, who in 1676 was the first to measure the speed of light. Licence: MIT OR Apache-2.0.
