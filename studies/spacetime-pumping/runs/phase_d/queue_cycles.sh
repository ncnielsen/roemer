#!/bin/bash
# CANCELLED 16 Dec 2026 (owner's decision, independent review of 16 Dec, "Cancelled: the pump study's remaining
# simulations"): don't resume this queue. Results, run files and checkpoints are kept as they are.
echo "this queue was cancelled on 16 Dec 2026; see runs/phase_d/CANCELLED.md" >&2; exit 1
# Phase D queue 2: K = 3 and K = 2 turns, circular polarisation (K = 1, both signs),
# then the pump-rate ladders (dt = 1.5 with K = 2, dt = 0.5 with K = 3; added 8 Dec).
# Then the pump-rate-2 ladder with the low-storage RK (r2g_*, added 9 Dec; the CPU
# runs the same points with RK4, queue_rate2_cpu.sh), preceded by the out-of-plane
# spin pumps (sa_* spin aligned, sn_* anti-aligned; added 9 Dec) and K = 6 at rate 1.5
# (k6r05_*, after two extra weak r05 points), then the Komar check (r05k_*, added 10 Dec; needs the binary with `komar`)
# and the resolution check at h = 0.085 (r05f_*, added 9 Dec; Komar columns from 10 Dec).
# 10 Dec (after review): a third resolution h = 0.149 (r05c_*, with komar) before r05f, and the two saturated r05f points
# (eps1e-2, eps1e-1), which add least to the open question, moved to the very end.
# 10 Dec, second review: pulses of later turns arrive defocused (review A1), so the runs whose value
# depends on equal turns (k6r05_eps5e-2, r2g_*) go after the transient checks r05k, r05c, r05f.
# 10 Dec: f05_* (rate 1.5, K = 3, focus at the emitter: equal turns) after the r05f weak points.
# 10 Dec: f75_* (equal turns at the baseline rate, out-of-core) and r05x_* (box test, out-of-core) after f05.
# Resumable (same command).
cd ~/git/tensor
R=studies/spacetime-pumping/runs/phase_d
# Guards (review C4, C5, 10 Dec): refuse a second start of this queue (lock held by the
# runner for its lifetime), and parse every run file before the first point starts.
exec 9>/tmp/phase_d_gpu_queue.lock
flock -n 9 || { echo "queue_cycles.sh: already running (lock held)"; exit 1; }
# 0.10: the inputs are now the format-1 .toml files (the format-0 .run inputs were converted losslessly and removed)
FILES="$R/k3_linear.toml $R/k3_eps1e-6.toml $R/k3_eps2e-3.toml $R/k3_eps1e-2.toml $R/k3_eps3e-2.toml $R/k3_eps1e-1.toml $R/k2_linear.toml $R/k2_eps1e-6.toml $R/k2_eps2e-3.toml $R/k2_eps1e-2.toml $R/k2_eps3e-2.toml $R/k2_eps1e-1.toml $R/cp1_linear.toml $R/cp1_eps1e-6.toml $R/cp1_eps2e-3.toml $R/cp1_eps1e-2.toml $R/cp1_eps3e-2.toml $R/cp1_eps1e-1.toml $R/cm1_linear.toml $R/cm1_eps1e-6.toml $R/cm1_eps2e-3.toml $R/cm1_eps1e-2.toml $R/cm1_eps3e-2.toml $R/cm1_eps1e-1.toml $R/r15_linear.toml $R/r15_eps1e-6.toml $R/r15_eps2e-3.toml $R/r15_eps1e-2.toml $R/r15_eps3e-2.toml $R/r15_eps1e-1.toml $R/r05_linear.toml $R/r05_eps1e-6.toml $R/r05_eps2e-3.toml $R/r05_eps1e-2.toml $R/r05_eps3e-2.toml $R/r05_eps1e-1.toml $R/sa_linear.toml $R/sa_eps1e-6.toml $R/sa_eps2e-3.toml $R/sa_eps1e-2.toml $R/sa_eps3e-2.toml $R/sa_eps1e-1.toml $R/sn_linear.toml $R/sn_eps1e-6.toml $R/sn_eps2e-3.toml $R/sn_eps1e-2.toml $R/sn_eps3e-2.toml $R/sn_eps1e-1.toml $R/r05_eps1e-3.toml $R/r05_eps5e-3.toml $R/k6r05_linear.toml $R/k6r05_eps1e-6.toml $R/k6r05_eps2e-3.toml $R/k6r05_eps3e-2.toml $R/r05k_eps1e-6.toml $R/r05k_eps1e-3.toml $R/r05k_eps2e-3.toml $R/r05c_linear.toml $R/r05c_eps1e-6.toml $R/r05c_eps1e-3.toml $R/r05c_eps2e-3.toml $R/r05f_linear.toml $R/r05f_eps1e-6.toml $R/r05f_eps2e-3.toml $R/f05_linear.toml $R/f05_eps1e-6.toml $R/f05_eps1e-3.toml $R/f05_eps2e-3.toml $R/f05_eps1e-2.toml $R/f05_eps3e-2.toml $R/f75_linear.toml $R/f75_eps1e-6.toml $R/f75_eps1e-3.toml $R/f75_eps2e-3.toml $R/f75_eps1e-2.toml $R/f75_eps3e-2.toml $R/r05x_linear.toml $R/r05x_eps1e-6.toml $R/r05x_eps1e-3.toml $R/r05x_eps2e-3.toml $R/k6r05_eps5e-2.toml $R/r2g_linear.toml $R/r2g_eps1e-6.toml $R/r2g_eps2e-3.toml $R/r2g_eps1e-2.toml $R/r2g_eps3e-2.toml $R/r2g_eps1e-1.toml $R/r05f_eps1e-2.toml $R/r05f_eps1e-1.toml"
./target-gpu/release/examples/phase_d --check $FILES > /dev/null || { echo "queue_cycles.sh: run-file check failed"; exit 1; }
exec env RAYON_NUM_THREADS=16 ./target-gpu/release/examples/phase_d $FILES
