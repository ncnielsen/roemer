# What the tests guarantee

Before you build on a simulation, you'll want to know why you should believe it. The evidence that the code
is right (the kinds of tests, CPU and GPU agreeing bit for bit, the
standard benchmarks compared with published results, the known failures) is collected on the
website's [Verification](https://numericalsolution.com/verification.html) page.

You don't have to take that page's word for it: the tests are part of the repository, and you can run them
yourself.

```sh
cargo test --release                       # the whole suite; GPU tests run where a CUDA or HIP device is found
cargo test --release -p numerical-relativity z4c_grid   # one module
cargo test --release -- --ignored          # also the longer tests
```

The longer benchmarks (1000 crossing times) are not part of the test suite; they're run with
`nr-run testbed`. See
[Standard benchmarks](benchmarks.md).
