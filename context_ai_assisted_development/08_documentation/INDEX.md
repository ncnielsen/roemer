# Documentation — Index

Formal LaTeX documents, each with its compiled PDF next to it.

- [running_on_another_machine.md](running_on_another_machine.md) — how to run the simulations on another (Linux/WSL2) machine: copying the Enzyme toolchain, build flags (keep `-Zautodiff=Enable` when setting RUSTFLAGS), threads, sharing with games, bringing results back
- [gpu_machine_and_port.md](gpu_machine_and_port.md) — the compute machines (laptop, gaming PC with RTX 4090 on Ubuntu 26.04 LTS), why the 4090 is worth a CUDA port (bandwidth, FP64 limits, VRAM), SSH access set-up, and the module-by-module port plan
- [distribution_plan.md](distribution_plan.md) — living plan for releasing the code: packaging (crates, features, stable build), versioning (SemVer, file formats, provenance, citation), documentation (rustdoc, mdBook guide on numericalsolution.com/docs), decisions log to fill in
- [api_design.md](api_design.md) — draft public API for release 0.1 (traits System/Matter/InitialData/Observer, Simulation builder with CPU/GPU/out-of-core backends, crate renames, TOML run files, tensor crate on stable); for review
- [release_0.10_checklist.md](release_0.10_checklist.md) — release 0.10.0: what must hold before publishing, release tests, exact publish commands in order, website and guide steps, checks afterwards
- [release_0.11_checklist.md](release_0.11_checklist.md) — release 0.11.0: the same for 0.11, with the two placeholders to fill (cosmology, card tests)
- [release_0.12_checklist.md](release_0.12_checklist.md), [release_0.13_checklist.md](release_0.13_checklist.md) — the same for 0.12.0 and 0.13.0; the audits of their gates: [release_gate_0.12.md](release_gate_0.12.md), [release_gate_0.13.md](release_gate_0.13.md)
- [plan_multi_gpu.md](plan_multi_gpu.md) — one run on several GPUs in one machine (D50, D55): facts found in the code, the design (boxes cut into blocks, a queue per card, bit-identical), the performance model ([plan_multi_gpu_model.py](plan_multi_gpu_model.py)), steps with pass marks, questions, risks
- [plan_scaling_matrix.md](plan_scaling_matrix.md) — which evolver runs at which level of scaling, from the code; what is missing, the work items by version and the experiments that decide the uncertain ones (D57); [scaling_matrix.json](scaling_matrix.json) — the short table, the one source of the website's Scalability page
