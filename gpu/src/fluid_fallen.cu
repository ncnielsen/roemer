// How many child cells the prolongation's fall-back changed (solver::prolong_fallback; compiled after fluid_cells.cu): a kernel of
// its own, which only reads the trials' codes. It changes nothing of the state.

// After the three trials of fc_ghost_check (or mh_ghost_check) and their steps: the ghost cells of every parent cell with a
// child that had no primitives (bit 1) go to counts[0]; those whose parent's value was tried (bit 2) and kept (no bit 4) to counts[1].
// One thread per parent cell; the active cells' code is 0.
extern "C" __global__ void fc_count_fallen(const int* __restrict__ code, int nc, int ghost, int* __restrict__ counts) {
    int np = nc / 2;
    long long t = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= (long long)np * np * np) return;
    int c[3] = {2 * (int)(t / ((long long)np * np)), 2 * (int)((t / np) % np), 2 * (int)(t % np)};
    int bits = 0, ghosts = 0;
    for (int d = 0; d < 8; d++) {
        int q[3] = {c[0] + (d >> 2), c[1] + ((d >> 1) & 1), c[2] + (d & 1)};
        bits |= code[((long long)q[0] * nc + q[1]) * nc + q[2]];
        bool active = true;
        for (int a = 0; a < 3; a++) active = active && q[a] >= ghost && q[a] < nc - ghost;
        if (!active) ghosts++;
    }
    if ((bits & 1) == 0) return;
    atomicAdd(counts, ghosts);
    if ((bits & 2) != 0 && (bits & 4) == 0) atomicAdd(counts + 1, ghosts);
}
