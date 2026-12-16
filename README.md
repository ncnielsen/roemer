<p align="center"><picture><source media="(prefers-color-scheme: dark)" srcset="docs/logo/nr-logo-dark.svg"><img src="docs/logo/nr-logo-light.svg" alt="Roemer (NR)" width="320"></picture></p>

# Roemer

**Roemer** is open-source numerical relativity in Rust, on hardware anyone can buy: black holes, neutron stars and
gravitational waves, on the processor or on NVIDIA and AMD graphics cards, every GPU result verified to the
last bit. This repository holds its crates (named `numerical-relativity…`), its benchmarks, and the studies done
with it. The name honours Ole Rømer, who first measured the speed of light (1676).

Everything about Roemer is documented once, on the website, and this file links to it:

| What | Where |
|---|---|
| Features, status, comparison with other codes, the crates, how to cite, releases | [Software](https://numericalsolution.com/software.html) |
| Installation, first run, run files, outputs, the library, your own matter, GPU, design | [Docs](https://numericalsolution.com/docs/index.html) (source: `docs/guide/`) |
| Tests, CPU = GPU bit for bit, standard benchmarks, known failures | [Verification](https://numericalsolution.com/verification.html) |
| Studies done with the software | [Studies](https://numericalsolution.com/studies.html) |
| What comes next | [Roadmap](https://numericalsolution.com/roadmap.html) |
| Every change | [`CHANGELOG.md`](https://github.com/ncnielsen/roemer/blob/main/CHANGELOG.md) |

API documentation: [docs.rs/numerical-relativity](https://docs.rs/numerical-relativity).
Licence: MIT OR Apache-2.0 (your choice of either).

## Repository layout

| Folder | Contents |
|---|---|
| `solver/` | crate `numerical-relativity` (the core) |
| `gpu/` | crate `numerical-relativity-gpu` |
| `tensor-core/` | crate `numerical-relativity-tensor` |
| `roemer/` | crate `roemer`: the program `roemer` (`cargo install roemer`) and a facade of the core |
| `cluster/` | crate `numerical-relativity-cluster`, the library of `roemer cluster` (runs across machines) |
| `python/` | the Python package `numerical-relativity` (`import roemer`) |
| `legacy/` | the earlier ADM evolution (nightly, not published) |
| `studies/` | studies, one folder each ([`studies/README.md`](https://github.com/ncnielsen/roemer/blob/main/studies/README.md)) |
| `benchmarks/` | standard benchmarks and black-hole runs ([`benchmarks/README.md`](https://github.com/ncnielsen/roemer/blob/main/benchmarks/README.md)) |
| `docs/guide/` | the user guide (mdBook source, published on the website) |

## Building and testing

```sh
cargo test --release        # stable Rust; GPU tests are skipped without a CUDA device
cargo run --release -p roemer -- run --out results FILE.toml   # the program roemer (until 0.9: nr-run)
RUSTFLAGS="-Zautodiff=Enable" cargo +nightly test -p numerical-relativity-tensor --features autodiff -p legacy
```

## Citing

See [`CITATION.cff`](https://github.com/ncnielsen/roemer/blob/main/CITATION.cff).

## Contributing

Issues and pull requests are welcome. Unless you state otherwise, any contribution you
intentionally submit for inclusion in this work, as defined in the Apache-2.0 licence, is
dual licensed as above, without additional terms or conditions.
