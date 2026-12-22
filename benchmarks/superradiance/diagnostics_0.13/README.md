# The two processor runs behind the layout rule (21 and 22 December 2026)

`solver/examples/superradiance_box.rs`, arguments `0.99 0.05 N 4 160 0.9 0.5 2.0` (spin, finest spacing, points per box,
levels, end, excision radius, dissipation, output interval), N = 69 (`box_h05_n69.log`, finest half-width 1.7M, stopped at 144M by the
stopping rule, late) and N = 81 (`box_h05_n81.log`, 2.0M, to 160M). Columns: the first line of each file. rms Z between the
horizon and Kerr r 1.5M (first shell, third number): 1.19·10⁻² at 64M to 1.00·10⁻¹ at 144M with 69 points (0.027 per M);
8.6·10⁻⁴ at 56M to 1.05·10⁻³ at 160M with 81 (0.002 per M). Since the layout rule both layouts need `SR_ANY_LAYOUT=1`.
