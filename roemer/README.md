# roemer

**Roemer** is open-source numerical relativity in Rust: black holes, neutron stars and gravitational waves, on the
processor or on NVIDIA and AMD graphics cards, every GPU result verified to the last bit. Website and guide:
<https://numericalsolution.com>; source: <https://github.com/ncnielsen/roemer>.

This crate is the program `roemer`, which runs, checks and converts TOML run files (resumable queues, one HDF5
output per run):

```sh
cargo install roemer                    # the program
cargo install roemer --features pump    # with the spacetime-pumping study's run files (format 1)
roemer check run.toml
roemer run --out results run.toml
roemer farm run 120                     # the run farm: runs across machines over SSH
```

Until 0.9 the program was called `nr-run` and the farm was the program `nr-farm`; the commands and flags are the
same (`nr-farm status` is now `roemer farm status`).

It is also a facade under the software's name: it re-exports the core crate
[`numerical-relativity`](https://crates.io/crates/numerical-relativity) unchanged, with the same version, and the
program's library is `roemer::cli`. For the bare library, without the program, the farm (crate `roemer-farm`)
and the GPU crate:

```toml
roemer = { version = "0.8", default-features = false }
```

The name honours Ole Rømer, who in 1676 was the first to measure the speed of light. Licence: MIT OR Apache-2.0.
