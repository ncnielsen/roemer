<p align="center"><img src="https://numericalsolution.com/img/roemer/roemer-lockup.svg" alt="Roemer" width="420"></p>

# Roemer

**Roemer** is open-source numerical relativity in Rust, on hardware anyone can buy: black holes, neutron stars and
gravitational waves, on the processor or on NVIDIA and AMD graphics cards, and tested to give the processor's results on them to the
last bit. This repository holds its crates (`roemer`, `roemer-core`, `roemer-gpu`), its benchmarks, its research projects and its
reproductions of published papers. The name honours Ole Rømer, who first measured the speed of light (1676).

Everything about Roemer is documented once, on the website, and this file links to it:

| What | Where |
|---|---|
| Features, status, comparison with other codes, the crates, how to cite, releases | [Software](https://numericalsolution.com/software.html) |
| Installation, first run, run files, outputs, the library, your own matter, GPU, design | [Docs](https://numericalsolution.com/docs/index.html) (source: `docs/guide/`) |
| Tests, CPU and GPU computationally equivalent, standard benchmarks, reproductions of published papers, known failures | [Verification](https://numericalsolution.com/verification.html) |
| Research done with the software | [Research](https://numericalsolution.com/research.html) |
| What comes next | [Roadmap](https://numericalsolution.com/roadmap.html) |
| Every change | [`CHANGELOG.md`](https://github.com/ncnielsen/roemer/blob/main/CHANGELOG.md) |

API documentation: [docs.rs/roemer-core](https://docs.rs/roemer-core).
Licence: MIT OR Apache-2.0 (your choice of either).

On 25 December 2026 the public history of this repository was replaced. It now begins at version 0.1.0, some research projects are no longer part of it, and the commit numbers have changed. For the checks that remain, the criteria and their dates are unchanged, except that one plan no longer lists two test cases of a removed project.

## Repository layout

| Folder | Contents |
|---|---|
| `solver/` | crate `roemer-core` (in Rust code: `roemer_core`) |
| `gpu/` | crate `roemer-gpu` (in Rust code: `roemer_gpu`) |
| `roemer/` | crate `roemer`: the program `roemer` (`cargo install roemer`) and a facade of the core |
| `python/` | the Python package `roemer` (`import roemer`) |
| `research/` | research projects, one folder each ([`research/README.md`](https://github.com/ncnielsen/roemer/blob/main/research/README.md)) |
| `verification/` | reproductions of published papers, one folder each ([`verification/README.md`](https://github.com/ncnielsen/roemer/blob/main/verification/README.md)) |
| `benchmarks/` | standard benchmarks and black-hole runs ([`benchmarks/README.md`](https://github.com/ncnielsen/roemer/blob/main/benchmarks/README.md)) |
| `docs/guide/` | the user guide (mdBook source, published on the website) |

## Building and testing

```sh
cargo test --release        # stable Rust; GPU tests are skipped without a CUDA device
cargo run --release -p roemer -- run --out results FILE.toml   # the program roemer
```

## Citing

See [`CITATION.cff`](https://github.com/ncnielsen/roemer/blob/main/CITATION.cff).

## Contributing

Issues and pull requests are welcome. Unless you state otherwise, any contribution you
intentionally submit for inclusion in this work, as defined in the Apache-2.0 licence, is
dual licensed as above, without additional terms or conditions.

How the code is divided, and the rules it is held to, is in the guide's page [Design](https://github.com/ncnielsen/roemer/blob/main/docs/guide/src/design.md).
