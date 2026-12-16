# Installation

There are two ways in: the `roemer` program, if you want to run simulations from run files, and the
libraries, if you want to call the software from your own Rust code. If you're not sure, start with the program.
Neither needs a GPU or anything beyond stable Rust; the GPU and nightly parts below are optional.

## The program

```sh
cargo install roemer
```

You'll need [Rust](https://rustup.rs) (stable, 1.88 or newer). `roemer` runs on the CPU anywhere; for the
GPU, see below. If you also want to run the spacetime-pumping study's run files (format 1), install it with
the `pump` feature: `cargo install roemer --features pump`.

Until 0.9 the program was called `nr-run`; the commands and flags are the same (`nr-run run` is now
`roemer run`), and the run farm nr-farm is now `roemer cluster` ([Running on several machines](cluster.md)). If you
have the old programs installed, `cargo uninstall nr-run nr-farm` removes them.

## The libraries

To use the software from your own program, add it to your `Cargo.toml`:

```toml
[dependencies]
numerical-relativity = "0.8"
numerical-relativity-gpu = "0.8"     # optional: GPU backend (CUDA and HIP)
```

The core crate is also available under the software's name, **Roemer**: the crate `roemer` (the program's
crate) is a facade that re-exports `numerical-relativity` unchanged, with the same version. Without its default
feature `cli` it is the bare library, without the program and the GPU crate:

```toml
[dependencies]
roemer = { version = "0.8", default-features = false }
```

With the feature (the default), `roemer::cli::main_with` is the whole program, for building your own copy with
extensions (see [Extensions](extensions.md)). To write `roemer::…` in your code while depending on the core crate
itself, let Cargo rename it:

```toml
[dependencies]
roemer = { package = "numerical-relativity", version = "0.8" }
```

## GPU requirements

You don't need a graphics card, but if you want to use one, here's what it takes:

- **NVIDIA:** a GPU with double precision, the NVIDIA driver, and the **NVRTC** library (part
  of the CUDA toolkit, or the `cuda-nvrtc` package).
- **AMD:** Linux with ROCm (the HIP runtime and **hipRTC**) and a card on ROCm's support list.
- No CUDA is needed to *build*. The kernels are compiled at run time for the GPU found, and
  the CUDA driver is loaded at run time.
- **Memory:**
  - in-core, about 1 kB per grid point with classical RK4, half that with the low-storage
    integrator;
  - out-of-core, about 770 bytes per point of *host* memory (pinned), with the GPU holding
    only slabs.

## Nightly parts (optional)

Everything builds on stable Rust, so you can skip this section unless you need one of the two things that
require nightly Rust with [Enzyme](https://enzyme.mit.edu) (automatic differentiation):

- the `autodiff` feature of `numerical-relativity-tensor` (exact metric derivatives
  instead of 4th-order finite differences);
- the unpublished `legacy` crate in the repository (the earlier ADM evolution).

```sh
RUSTFLAGS="-Zautodiff=Enable" cargo +nightly test -p numerical-relativity-tensor --features autodiff
```

## From source

If you'd rather build from the repository, to run the tests or work on the code itself:

```sh
git clone https://github.com/ncnielsen/roemer
cd tensor
cargo test --release            # GPU tests are skipped without a GPU
cargo build --release -p roemer # the program: target/release/roemer
```
