<p align="center"><img src="https://numericalsolution.com/img/roemer/roemer-lockup.svg" alt="Roemer" width="420"></p>

# Roemer for Python (`numerical-relativity`)

> **Version 0.8.0, the first regular release** of the Python interface (layer 1): run and check run files, read their
> results as NumPy arrays, and analyse gravitational waveforms. Building simulations from Python comes later. Wheels for
> Linux x86_64; on other platforms pip builds it from source (needs Rust).

The Python interface to **Roemer**, the numerical-relativity software (<https://numericalsolution.com>). Import it as
`numerical_relativity` or, the same module under its name, `roemer`: check and run
format-2 run files, read their results as NumPy arrays, and analyse gravitational waveforms.

```python
import numerical_relativity as nr

print(nr.check("star.toml"))
h5 = nr.run("star.toml", out="results")
res = nr.load(h5)
print(res.series["fluid"]["rho_c"])
```

See the guide's chapter "Python" for the whole interface. Licence: MIT OR Apache-2.0.

Install: `pip install numerical-relativity`. The GPU is used when an NVIDIA card with its driver is present (CUDA is
loaded at run time); otherwise the processor.
