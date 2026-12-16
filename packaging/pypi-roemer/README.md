<p align="center"><img src="https://numericalsolution.com/img/roemer/roemer-lockup.svg" alt="Roemer" width="420"></p>

# roemer

**Roemer** is open-source numerical relativity: black holes, neutron stars and gravitational waves, on the processor
or on NVIDIA and AMD graphics cards, every GPU result verified to the last bit (<https://numericalsolution.com>).

`pip install roemer` installs [`numerical-relativity`](https://pypi.org/project/numerical-relativity/), Roemer's
Python interface, with the same version. It provides both `import roemer` and `import numerical_relativity`
(the same module):

```python
import roemer as nr

print(nr.check("star.toml"))
res = nr.load(nr.run("star.toml"))
```

The name honours Ole Rømer, who in 1676 was the first to measure the speed of light. Licence: MIT OR Apache-2.0.
