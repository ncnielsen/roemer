p='<SCRATCH>/reviews/gh-sgb-cosmo.md'
s=open(p).read()
def r(a,b):
    global s
    assert s.count(a)==1,(s.count(a),a[:80])
    s=s.replace(a,b)
r("""themselves checked with the Bianchi identity at 60 digits (the divergence of the tensor equation is −∂φ times the scalar one: 1e-60); the module's expanded
  terms equal them to 1.5e-62.""","""their factor 8 and its sign fixed by the Bianchi identity (∇^a(P_acbd ∇^c∇^d β) = −𝒢 ∂_b β/8 at 60 digits, so the divergence of the tensor equation is the
  scalar one); the module's expanded terms equal them to 1.5e-62 (with −8, 4 or −4 the difference is 0.02 to 0.08).""")
r("""The static scalar of the decoupling limit (`decoupled_scalar`) is a solution up to order λ².""","""The static scalar of the decoupling limit
  (`decoupled_scalar`) leaves |∂_t²φ|/(λ𝒢) = 8.7e-6 at λ = 1e-3 and 5.3e-8 at 1e-4: a solution up to terms of order λ², as it must be.""")
r("""its derivatives equal a direct sum over the modes. The same seed gives the same large-scale modes on a finer grid.""","""its derivatives equal a direct sum over the modes. A mode's amplitude depends on the seed and its wave numbers only
  (`W/cosmology/random_field.rs:51`, READ), so a finer grid of the same box keeps the same large-scale field.""")
r("""- A wrong sign or factor in the damped-wave gauge (GSC-4); no test runs the gauge at all, only its chain rule at a point.
- An excised sphere in the wrong place: the reader's test tries radius = −1 only (`W/gh/tests.rs:554`).""","""- A wrong sign or factor in the damped-wave gauge (GSC-4); the only evolutions with it compare the card with the processor (`gpu/src/gh.rs:588, 653`).
- An excised sphere in the wrong place: the reader's tests try 0, −1, nan and inf (`W/gh/tests.rs:572, 661`), never a radius beyond the horizon.""")
r("""- sGB: the point tests are strong (they use identities), but no run test has a boundary near enough to matter, and none compares the scalar's profile outside the horizon with `decoupled_scalar`.""","""- sGB: the point tests are strong and independent (identities such as the divergence of the tensor equation, `W/sgb/tests.rs:323`; the static scalar stays, `W/sgb/grid_tests.rs:124`): keep them. But they hold the band at the exact values
  (`W/sgb/grid_tests.rs:85`), which an sGB run file cannot even ask for: every run has the radiative rule.""")
r("""  the radiative band appears only in tests that the card and the processor agree (`gpu/src/gh.rs:590,618,655`, `gpu/src/sgb.rs:84,114`). Also on `main`: yes.""","""  sGB the same: `Fixed` in the tests (`W/sgb/grid_tests.rs:85`), always `Radiative` in runs (`W/sgb/run.rs:45`). The radiative band appears only in tests that the card and the processor agree (`gpu/src/gh.rs:590,618,655`,
  `gpu/src/sgb.rs:84,114`). Also on `main`: yes.""")
r("""so `constraint_field` on such a grid reads wrong fields without an error,
  `W/gh/grid.rs:589-591`), `:155` ("The GPU kernels are the GH system's": sGB has its own).""","""so `constraint_field` on such a grid reads wrong fields without an error,
  `W/gh/grid.rs:589-591`; nor does its kernel use `GhKernel::derivs`, it has its own `jet`), `:155` ("The GPU kernels are the GH system's": sGB has its own).""")
open(p,'w').write(s)
print("ok")
