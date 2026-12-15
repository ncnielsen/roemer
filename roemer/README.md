# roemer

**Roemer** is open-source numerical relativity in Rust: black holes, neutron stars and gravitational waves, on the
processor or on NVIDIA and AMD graphics cards, every GPU result verified to the last bit. Website and guide:
<https://numericalsolution.com>; source: <https://github.com/ncnielsen/tensor>.

This crate is a facade under the software's name: it re-exports the core crate
[`numerical-relativity`](https://crates.io/crates/numerical-relativity) unchanged, with the same version.
`cargo add roemer` and `cargo add numerical-relativity` give the same software.

The name honours Ole Rømer, who in 1676 was the first to measure the speed of light. Licence: MIT OR Apache-2.0.
