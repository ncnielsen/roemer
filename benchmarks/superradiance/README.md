# Superradiance: the runs behind the guide's numbers

A Proca test field round a Kerr black hole of spin 0.99M, Mμ = 0.4, evolved with `gpu/examples/superradiance.rs`
(columns of the `.csv`: t, energy, angular momentum, seconds, the amplitude's real and imaginary parts; each line of
`.csv.shells`: per shell between Kerr radii, energy, angular momentum and the root mean square of the Gauss-constraint
field Z, then the azimuthal profiles).

| file | command (arguments after `superradiance OUT.csv`) | what it shows |
|---|---|---|
| `h1_f_h05` | `SR_FILTER=0.3592,80,480`, `0.99 0.4 0.05 81 5 400 0.90 0.5 0.8` | the growth rate: Mω_I 2.196·10⁻⁴ (Dolan 2018, Table I: 2.36943·10⁻⁴, −7.3 %), Mω_R 0.35921 (+0.002 %) |
| `v1_f_h05_n101` | `SR_FILTER=0.3592,80,480`, `0.99 0.4 0.05 101 5 400 0.90 0.5 0.8` (0.13: `h1_f_h05` with only the finest box enlarged to hold the ergoregion, half-width 2.5M) | Mω_I 2.2573·10⁻⁴ from the energy (−4.73 %, inside the 5 % mark, whose limit is 2.2510·10⁻⁴), 2.2574·10⁻⁴ from the angular momentum; 50M windows 2.234 to 2.280·10⁻⁴; Mω_R 0.359212 (+0.0016 %); rms Z near the horizon 2.9 to 3.2·10⁻⁴ over 400M |
| `v2_f_h05_n121` | the same with `121` points (half-width 3.0M; program 5fa6128, resumed near the end of the filter with 4c6e31f after the card's memory ran out) | Mω_I 2.2593·10⁻⁴ (−4.65 %), 2.2596·10⁻⁴ from the angular momentum; 50M windows 2.222 to 2.290·10⁻⁴; Mω_R 0.359209 (+0.0010 %); rms Z 2.9 to 3.2·10⁻⁴ |
| `i1_fine_h025` | `SR_BLOB=1`, `0.99 0.4 0.025 137 4 100 0.90 0.5 2.0` | the stability test on a finer grid: rms Z between the horizon and 1.5M grows from 68M on, 0.010 to 0.023 per M (0.0033 per M at h = 0.05M) |

`i1_fine_h025` failed the rule written before it (exponential growth of rms Z near the horizon: no growth rate on
these copies counts). 0.12 put that down to the excision surface's closure. The likelier cause is the layout: its finest
box reached only 1.7M, inside the ergoregion, and at 0.05M the same layout grows as well (0.027 per M from 64M to 144M)
while with a half-width of 2.0M it grows at 0.002 per M (56M to 160M) (`solver/examples/superradiance_box.rs`; plan and marks of the 0.13 runs:
`plan_validation_0.13.md`). A run at 0.025M with a box that holds the ergoregion has not been made.

`growth_rate.py FILE.csv ...` gives the numbers of the table from the `.csv` files (a straight line through ln E and
ln J against t over the run, Mω_I half its slope; Mω_R from the unwrapped phase of the amplitude; plain Python). On
`h1_f_h05` it gives 0.12's 2.196·10⁻⁴.
