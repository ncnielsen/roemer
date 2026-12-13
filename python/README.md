# numerical-relativity (Python)

> **Early alpha (0.8.0a1).** A first release of the Python interface: run and check run files, read their results as
> NumPy arrays, and analyse gravitational waveforms. Building simulations from Python comes later. Wheels for
> Linux x86_64 only for now (other platforms: build from source with maturin). The interface may still change.

The Python interface to the numerical-relativity software (<https://numericalsolution.com>): check and run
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
