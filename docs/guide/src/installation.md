# Installation

There are two ways in: the `roemer` program, if you want to run simulations from run files, and the
libraries, if you want to call the software from your own Rust code. If you're not sure, start with the program.
Neither needs a GPU or anything beyond stable Rust; the GPU and nightly parts below are optional.

## The program

```sh
cargo install roemer                   # for NVIDIA cards and for computers without a card
cargo install roemer --features hip    # for AMD cards
```

You'll need [Rust](https://rustup.rs) (stable, 1.89 or newer). `roemer` runs on the CPU anywhere; for the
GPU, see below.

## The libraries

To use the software from your own program, add it to your `Cargo.toml`:

```toml
[dependencies]
roemer-core = "0.18"    # in your code: roemer_core
roemer-gpu = "0.18"     # optional: GPU backend (CUDA and HIP); in your code: roemer_gpu
```

The core crate is also available under the software's name, **Roemer**: the crate `roemer` (the program's
crate) is a facade that re-exports `roemer-core` unchanged, with the same version. Without its default
feature `cli` it is the bare library, without the program and the GPU crate:

```toml
[dependencies]
roemer = { version = "0.18", default-features = false }
```

With the feature (the default), `roemer::cli::main_with` is the whole program, for building your own copy with
extensions (see [Extensions](extensions.md)). To write `roemer::…` in your code while depending on the core crate
itself, let Cargo rename it:

```toml
[dependencies]
roemer = { package = "roemer-core", version = "0.18" }
```

## GPU requirements

You don't need a graphics card, but if you want to use one, here's what it takes:

- **NVIDIA:** a GPU with double precision, the NVIDIA driver, and the **NVRTC** library (part
  of the CUDA toolkit, or the `cuda-nvrtc` package). With NVRTC 12.9 a run starts several seconds sooner than with 12.4,
  but the library must not be newer than the CUDA version that `nvidia-smi` shows for your driver, or the driver refuses its programs ([measured on NVIDIA cards](https://github.com/ncnielsen/roemer/blob/main/benchmarks/results/gpu_devices/survey_0.17.1_20261229/README.md)).
- **AMD:** Linux with ROCm (the HIP runtime and **hipRTC**) and a card on ROCm's support list. ROCm is found in the
  loader's path, in `$ROCM_PATH/lib` and under `/opt/rocm`. What to install, and a script for the tests:
  [`gpu/amd`](https://github.com/ncnielsen/roemer/tree/main/gpu/amd).
- No CUDA is needed to *build*. The kernels are compiled at run time for the GPU found, and
  the CUDA driver is loaded at run time.
- **Memory:**
  - with the whole grid on the card, 0.7 to 0.85 kB per grid point in vacuum with classical RK4, about half that with the
    low-storage integrator;
  - with [RAM expansion](gpu.md#ram-expansion) the boxes that do not fit the card wait in main memory: about 176 bytes per point in vacuum for each of them, and
    352 for one with finer boxes inside, beside the run's own copy of the state.

## From source

If you'd rather build from the repository, to run the tests or work on the code itself:

```sh
git clone https://github.com/ncnielsen/roemer
cd roemer
cargo test --release            # GPU tests are skipped without a GPU
cargo build --release -p roemer # the program: target/release/roemer
```
