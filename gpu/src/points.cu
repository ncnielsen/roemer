// The metric at the points of a box, for the magnetic field and for the faces with FOURTH_ORDER; compiled after fluid_cells.cu, only with one of
// them.

// CellFluid::vmetric_from (VMSZ per point) from fluid_cells.cu's vertex quantities
extern "C" __global__ void mh_vmetric(const double* __restrict__ vert, double* __restrict__ vm, BRICK int n) {
    long long npts = FC_STORED(n);
    long long p = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (p >= npts) return;
    const double* v = vert + p * VSZ;
    double* o = vm + p * VMSZ;
    for (int c = 0; c < 6; c++) o[VMG + c] = v[VG + c];
    o[VMSQ] = sqrt(fl_det(v + VG));
    o[VMAL] = v[VAL];
    for (int i = 0; i < 3; i++) o[VMBE + i] = v[VBE + i];
}
