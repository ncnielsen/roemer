# Testing on an AMD card

`test_day.sh` checks the computer, runs the short tests, then every GPU test and regression test (called "golden" in the code: a saved run repeated, which must give exactly the same numbers), each compared with the
processor to the last bit. It can be stopped at any time and goes on where it stopped; it writes one summary per session.

```
git clone https://github.com/ncnielsen/roemer.git && cd roemer
gpu/amd/test_day.sh check                # what is missing, in seconds
UNTIL=05:45 gpu/amd/test_day.sh          # everything; stops by itself at 05:45. The same command goes on next time
gpu/amd/test_day.sh summary              # what is done so far
```

**Built elsewhere.** `gpu/amd/pack_tests.sh` builds the tests on another computer (no card and no ROCm needed) and packs them
with the sources into one file of about 35 MB. The computer with the card then needs neither Rust nor git:

```
tar --zstd -xf roemer-amd-<commit>.tar.zst -C /var/tmp
/var/tmp/roemer-amd-<commit>/gpu/amd/test_day.sh check
```

The folder must stay there: the programs hold its path. The programs need a C library of the version the script names at its
end (2.39 when built on glibc 2.43; Ubuntu 26.04 has 2.43). The kernels are compiled on the computer with the card. Three tests
compile a C++ program for the processor and need `g++` there.

**Memory.** 16 GB in the computer and 16 GB on the card should be enough. The largest test, `gpu_ram_expansion_throughput`, needs
about 5.5 GB in the computer and, by its arrays, at most as much on the card; every other test, measured in emulation,
stayed below 1.7 GB for both together (90 of the 153 were stopped after 15 seconds, so what they use later was not seen). Compiling the largest kernel program takes 0.4 GB,
building the tests at most 1.4 GB per compiler process (the linker not counted), so the script builds with one process per 2 GB. Tests
run one at a time. A test for which there is not enough memory is not run, one that leaves the computer less than 0.7 GB is
stopped, and the summary names both with the reason.

## What has been tested

The full tests, on one card, a Radeon RX 9070 XT (gfx1201, HIP 7.1.52801-9999), in December 2026:

| Version | GPU tests on the card |
|---|---|
| 0.16 | all 410 passed, one of them after a correction of the test itself |
| 0.17.0 | 258 of 432 have run and passed; the other 174 have not run with this version |

An Instinct MI350X passed all 30 basic tests of 0.17.1 ([the survey of cards](../../benchmarks/results/gpu_devices/survey_0.17.1_20261229/README.md)), and an Instinct MI300X those of an earlier version. Other AMD cards are not tested.

The tests compare every value with the processor's; 0 differ. The release integration test has run on an RTX 4090 only.

## What to install

Needed: the kernel's `amdgpu` driver, ROCm's HIP runtime with hipRTC, a C++ compiler and Rust. The rest of ROCm (its
mathematics and machine-learning libraries) is not used.

| System | ROCm for a Radeon RX 9070 XT (gfx1201) |
|---|---|
| Ubuntu 26.04.1 (kernel 7.0), 24.04.5 (kernel 7.0 HWE) | supported by AMD with ROCm 10.2.0 [1] |
| Ubuntu 26.04, its own archive | `libamdhip64-7` and `libhiprtc7` 7.1.0 [2]; every kernel program compiles with them |
| Debian 13 | AMD publishes ROCm 10.2.0 packages for it [3], but does not list this card under Debian [1] |

gfx1201 is the RX 9070 XT's architecture in LLVM's list of processors [4]. Sources read on 23 December 2026.

**ROCm 10.2 from AMD** (for Debian 13 write `debian13` in place of `ubuntu2604`) [3]:

```
sudo apt install build-essential curl git wget gpg
sudo mkdir -p -m 0755 /etc/apt/keyrings
wget https://stable.repo.amd.com/rocm/gpg/packages.gpg -O - | gpg --dearmor | sudo tee /etc/apt/keyrings/amdrocm.gpg > /dev/null
sudo tee /etc/apt/sources.list.d/amdrocm-stable.sources << EOF
Types: deb
URIs: https://stable.repo.amd.com/rocm/core/packages/ubuntu2604/
Suites: stable
Components: main
Architectures: amd64
Signed-By: /etc/apt/keyrings/amdrocm.gpg
EOF
sudo apt update && sudo apt install amdrocm-runtime10.2
sudo usermod -aG render,video $USER      # then log out and in
```

`amdrocm-runtime10.2` brings the runtime, hipRTC and the compiler; AMD's page installs all of ROCm (`amdrocm10.2`). The
libraries lie in `/opt/rocm/core-10.2/lib`, where Roemer looks by itself. **Or from Ubuntu 26.04's archive:**
`sudo apt install libamdhip64-7 libhiprtc7 rocminfo g++` (the first does not bring the second; the package `rocm` brings
both, with all the libraries that are not used).

**Driver:** AMD's page asks for its own `amdgpu` driver with Radeon cards [3]. The kernel's own driver is the simpler
first try: `gpu/amd/test_day.sh check` says whether it offers the card for computing (`/dev/kfd`). Rust: <https://rustup.rs>.

## Without a card

AMD's compiler makes code for a named card on any computer, so a kernel that does not compile, or whose compiled code would
run wrongly, is found before the card is there. No installation or root needed (Debian or Ubuntu with the source of packages
above; otherwise fetch the three files from it by hand):

```
mkdir rocm && cd rocm
apt-get download amdrocm-runtime10.2 amdrocm-base10.2 amdrocm-sysdeps10.2
for f in *.deb; do dpkg-deb -x $f .; done
export ROCM_PATH=$PWD/opt/rocm/core-10.2; cd ..
cargo test --release -p roemer-gpu --features hip kernel_programs -- --nocapture
```

The test's own text (`gpu/src/kernel_programs_tests.rs`) says what it checks. `NR_AMD_TRIAL=1 gpu/amd/test_day.sh` tries the
script itself, with the kernels emulated on the processor.

[1] <https://rocm.docs.amd.com/projects/install-on-linux/en/latest/reference/system-requirements.html>
[2] <https://launchpad.net/ubuntu/resolute/+package/libamdhip64-7>
[3] <https://rocm.docs.amd.com/projects/install-on-linux/en/latest/install/quick-start.html>
[4] <https://llvm.org/docs/AMDGPUUsage.html#processors>
