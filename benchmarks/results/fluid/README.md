# Stars of fluid: stored results

The files `tov-osc-*` and `tov_z4c_*` are the outputs and logs of oscillating stars at several spacings.

## Hot stars at constant entropy

A hot clump is built at a constant specific entropy and a uniform Y_e (`eos::isentrope`, `Tov::solve_isentrope`). The slice of the table
stops where T reaches the table's lowest temperature (SFHo: 0.1 MeV, between 2 × 10⁷ and 7 × 10⁸ g/cm³ for clumps
with ρ_c = 10¹¹ g/cm³); a hot star has no zero-pressure surface inside a table, so its surface is a choice: that
density or a higher one. The rest masses hardly depend on it (0.1 % between 6 × 10⁷ and 2 × 10⁸ g/cm³ at
T_c = 2.6 MeV), the radii do (400 and 388 km). The ignored test `sfho_hot_stars` reproduces the minimum bound masses of Cheong & Rosswog (2026):
"bound" there means in hydrostatic equilibrium; a clump with the same ρ_c, T_c and Y_e but less mass cannot hold
itself together. The table is SFHo of stellarcollapse.org; the numbers beside the paper's are in the [changelog](../../../CHANGELOG.md) of 0.10.

## Speed on a graphics card

On an RTX 4090 a step of the coupled star at n = 49 took 10.7 ms, about 40 times as fast as on the eight threads of a
laptop's processor; with the spacetime fixed, it took 3.0 ms (measured in December 2026 with a development version of 0.4).
