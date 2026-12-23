# The ADM mass when the metric far away is not δ: plan and marks, fixed before the code (23 December 2026)

**Question.** The `adm` observer evaluates M = (1/16π) ∮ (∂_jγ_ij − ∂_iγ_jj) nⁱ dS, which assumes γ_ij → δ_ij. The adjusted
superposition of two boson stars (Helfer et al. 2021, eq. 45) tends to another constant metric f_ij = 2δ_ij − ½[γ_B(x_A) + γ_A(x_B)]_ij, for
the head-on of 22 December about 0.955 δ. What is the mass then?

**Definition.** The same integral written covariantly with respect to the flat metric f: in coordinates where f_ij is constant,
M_f = (√det f / 16π) ∮ f^ik f^jl (∂_jγ_il − ∂_iγ_jl) n_k dS, with n and dS those of the coordinate sphere. For f = δ it is the present formula.
f comes from the initial data, where it is known exactly, not from a fit to the evolved metric. The run's outer boundary drives the metric to δ
in time; the number is meant for as long as the metric on the sphere is not reached by that.

**Output.** The columns t, M_ADM, J_z stay as they are, computed as now. Only a run whose data have f ≠ δ gets a fourth column, `M_ADM_f`.

**Marks.**
1. *Known mass.* A Schwarzschild hole of mass 1 in isotropic coordinates x', seen in coordinates x with x' = A x, A constant (a) 0.977 times the unit
   matrix, (b) symmetric with an off-diagonal element and three different eigenvalues between 0.9 and 1.1. Far metric f = AᵀA; the mass is 1 whatever A.
   The finite-radius error must be below 2M/R at R = 25, 50 and 100 and fall by a factor between 1.8 and 2.2 at each doubling; extrapolated from
   the two outer radii in 1/R the mass must be 1 to 0.5 %. The present number, extrapolated the same way, must be wrong by more than 1 % in (a), or the test
   tests nothing.
2. *f = δ.* The new formula gives the present number to round-off (relative 1e-12) on a grid.
3. *The adjusted binary.* f_ij from the data equals γ_ij evaluated at a distance of 10⁷ to 1e-6. On a grid the new number for the head-on's
   data (its own spacing 4, sphere at 200) is reported, without a mark: superposed data have no known mass.
4. *Nothing else changes.* No golden record changes; a run with f = δ writes the same file as before. Processor and GPU (emulated) agree in every bit
   for an adjusted binary with the new column, also after stop and resume.

## Result (23 December): all four marks met

1. Errors at R = 25, 50, 100: scaled 0.0627, 0.0310, 0.0154; sheared 0.0611, 0.0302, 0.0150. Extrapolated 0.99984 and 0.99985; the present
   formula gives 0.977 for the scaled coordinates. (`solver/src/spacetime/adm_far_tests.rs`)
2. Equal to 1e-12 for f = δ.
3. The far metric agrees with the data at 10⁷. The head-on's data: M_ADM 1.44093 and M_ADM_f 1.47479 on the sphere at 200, 1.44880 and 1.48285 at 100;
   M_ADM_f extrapolated 1.4667.
4. Emulated GPU equal to the processor, straight and resumed (`gpu/src/complex_scalar/far_metric_tests.rs`); golden runs unchanged.
