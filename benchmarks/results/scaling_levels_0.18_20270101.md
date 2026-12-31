# One time step at four levels of scaling, release 0.18.0, 1 January 2027

**Two black holes on four refinement levels of 65³ points** (1.1 million points), one coarse time step (8 of the finest):
`refined_speed 65 4 STEPS cpu|gpu`

| Hardware | Threads | Steps timed | s per coarse step |
|---|---|---|---|
| Intel Core i7-1185G7 (laptop) | 8 | 4, twice | 20.86, 20.35 |
| Ryzen 9 7950X3D | 16, bound to 8 cores | 3 | 14.29 |
| NVIDIA RTX 4090 | | 20, twice | 0.464, 0.492 |

The Ryzen computed another small job on other cores meanwhile. On 12 December 2026, with release 0.5, the same step took 28.8 s, 24.0 s and 0.58 s.

**RAM expansion:** one uniform grid of 201³ points, Einstein's equations with a Maxwell field (28 fields), low-storage Runge–Kutta, three steps:
`cargo test --release -p roemer-gpu --lib -- --ignored --nocapture gpu_ram_expansion_throughput`

| Card and its link | In the card's memory | With RAM expansion, slabs of 16 | of 40 | Moved per step |
|---|---|---|---|---|
| RTX 4090, PCIe Gen 3 | 0.522 s | 3.426 s (6.6 times) | 3.495 s (6.7 times) | about 36 GB, 10.5 GB/s |
| RX 9070 XT, 25 December 2026 ([record](gpu_devices/rx9070xt_8be32330_20261225/summary_20261225_235833.md)) | 1.083 s | 1.880 s (1.7 times) | 1.750 s (1.6 times) | about 36 GB, 20 GB/s |
