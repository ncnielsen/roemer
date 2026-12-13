# Installation

## The program

```sh
cargo install nr-run
```

You need [Rust](https://rustup.rs) (stable, 1.88 or newer). `nr-run` runs on the CPU
anywhere. For the GPU see below. To run the spacetime-pumping study's run files (format 1) as well:
`cargo install nr-run --features pump`.

## The libraries

```toml
[dependencies]
numerical-relativity = "0.5"
numerical-relativity-gpu = "0.5"     # optional: GPU backend (CUDA and HIP)
```

## GPU requirements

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

Everything builds on stable Rust. Two things need nightly Rust with
[Enzyme](https://enzyme.mit.edu) (automatic differentiation):

- the `autodiff` feature of `numerical-relativity-tensor` (exact metric derivatives
  instead of 4th-order finite differences);
- the unpublished `legacy` crate in the repository (the earlier ADM evolution).

```sh
RUSTFLAGS="-Zautodiff=Enable" cargo +nightly test -p numerical-relativity-tensor --features autodiff
```

## From source

```sh
git clone https://github.com/ncnielsen/tensor
cd tensor
cargo test --release            # GPU tests are skipped without a GPU
cargo build --release -p nr-run # the program: target/release/nr-run
```
