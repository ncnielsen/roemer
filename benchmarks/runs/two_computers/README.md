# Boson stars, Proca stars and a user's matter on two real computers

What emulation cannot show: the cards' own compilers, an NVIDIA and an AMD card side by side, and a real cable. (Design and results in emulation: `plan_multi_gpu.md`, section 4v.) Nothing here has run yet.

**Criterion, fixed before the runs:** for each of the three files no value of any series, table or field of the output differs between one card and two computers, whole and after a stop in the middle; and the log of the run on two computers shows blocks on both cards.

| File | What it is for |
|---|---|
| `boson_star_followed.toml` | a boson star whose finest boxes move with it |
| `proca_star_regridded.toml` | a Proca star (22 fields) whose box is laid anew around it |
| `scalar_field.toml`, written by the commands below | matter of the guide's extension, which only the first computer has |

## Commands

Both computers need the program from the same commit (`cargo build --release -p roemer`; with `--features hip` for an AMD card). A is the computer with the run, B the other one; put in their addresses on the cable.

On B:

```text
target/release/roemer assist --listen B:4040 --from A --again
```

On A, in the repository:

```text
cargo build --release -p roemer --example scalar_field
R=benchmarks/runs/two_computers
for f in boson_star_followed proca_star_regridded; do
  target/release/roemer run --out one $R/$f.toml
  target/release/roemer run --out two --computers B:4040 $R/$f.toml 2>&1 | tee two_$f.log
done
cat > scalar_field.toml <<END
format = 4
defaults = "0.17"
system = "vacuum"
[grid]
spacing = 0.2
points = 65
levels = 2
centre = [0.5, 0.0, -0.25]
[extension.scalar]
mass = 0.5
[initial_data]
kind = "scalar:pulse"
amplitude = 1e-2
[gauge]
eta = 2.0
[evolution]
t_end = 1.0
[evolution.damping]
kappa1 = 0.02
[[observe]]
kind = "constraints"
every = 0.25
r_out = 5.0
[device]
kind = "gpu"
block_points = 33          # every box in blocks, so that both computers get some
END
target/release/examples/scalar_field run --out one scalar_field.toml
target/release/examples/scalar_field run --out two --computers B:4040 scalar_field.toml 2>&1 | tee two_scalar_field.log
grep "blocks (on each card)" two_*.log
target/release/roemer cluster compare one two
```

For the resumed run, stop the run on two computers with Ctrl-C after its first checkpoint (`[checkpoint] minutes = 0.05` in a copy of the file), start it again with the same command, and compare as above.

The ordinary tests also run on a real card, two programs sharing it: `cargo test --release -p roemer-gpu --test golden_computers -- --test-threads=1 a_boson_star a_proca_star boxes_`.
