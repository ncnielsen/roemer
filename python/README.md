# numerical-relativity (Python)

The Python interface to the numerical-relativity software (<https://numericalsolution.com>): check and run
format-2 run files, read their results as NumPy arrays, and analyse gravitational waveforms.

```python
import numerical_relativity as nr

print(nr.check("star.toml"))
h5 = nr.run("star.toml", out="results")
res = nr.load(h5)
print(res.series["fluid"]["rho_c"])
```

See the guide's chapter "Python" for the whole interface. Licence: MIT or Apache-2.0.
