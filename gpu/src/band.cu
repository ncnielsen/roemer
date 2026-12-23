// The band of a box: its points within w of a face, in the order of memory (z runs fastest). Point k of the band of a
// box of nx·ny·nz points, k below band::points: a kernel for the band starts one thread per point of it, so that no
// thread of a group waits for the others outside the band.
__device__ __forceinline__ void band_point(long k, int nx, int ny, int nz, int w, int* c) {
    long plane = (long)ny * nz;
    if (nx > 2 * w && ny > 2 * w && nz > 2 * w) {
        long ends = plane - (long)(ny - 2 * w) * (nz - 2 * w); // band points of a plane between the slabs at x's ends
        long first = w * plane, between = (nx - 2 * w) * ends;
        if (k >= first && k < first + between) {
            k -= first;
            c[0] = w + (int)(k / ends);
            int r = (int)(k % ends), rows = w * nz, middle = (ny - 2 * w) * 2 * w;
            if (r >= rows && r < rows + middle) {
                r -= rows;
                c[1] = w + r / (2 * w);
                int z = r % (2 * w);
                c[2] = z < w ? z : z + nz - 2 * w;
                return;
            }
            if (r >= rows) r += (ny - 2 * w) * nz - middle;
            c[1] = r / nz;
            c[2] = r % nz;
            return;
        }
        if (k >= first) k += (nx - 2 * w) * plane - between;
    }
    c[0] = (int)(k / plane);
    int r = (int)(k % plane);
    c[1] = r / nz;
    c[2] = r % nz;
}
