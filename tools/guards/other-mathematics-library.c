// The functions of the system's mathematics library, each result moved to the neighbouring number, as another computer's library might give it.
// It shows which old checkpoints may be compared by their bits (solver/tests/common/old_checkpoints.rs): those that pass with it too.
//   cc -O2 -fno-builtin -shared -fPIC -o other.so tools/guards/other-mathematics-library.c -ldl
//   LD_PRELOAD=$PWD/other.so THE_TEST_PROGRAM every_old_checkpoint a_program
#define _GNU_SOURCE
#include <dlfcn.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

static double moved(double x) {
    if (x == 0.0 || x != x || x - x != 0.0) return x;
    uint64_t b;
    memcpy(&b, &x, 8);
    b ^= 1;
    memcpy(&x, &b, 8);
    return x;
}

#define ONE(f) \
    double f(double x) { \
        static double (*real)(double); \
        if (!real) real = (double (*)(double))dlsym(RTLD_NEXT, #f); \
        return moved(real(x)); \
    }
#define TWO(f) \
    double f(double x, double y) { \
        static double (*real)(double, double); \
        if (!real) real = (double (*)(double, double))dlsym(RTLD_NEXT, #f); \
        return moved(real(x, y)); \
    }

ONE(exp) ONE(exp2) ONE(expm1) ONE(log) ONE(log2) ONE(log10) ONE(log1p) ONE(cbrt)
ONE(sin) ONE(cos) ONE(tan) ONE(asin) ONE(acos) ONE(atan) ONE(sinh) ONE(cosh) ONE(tanh) ONE(asinh) ONE(acosh) ONE(atanh)
TWO(pow) TWO(atan2) TWO(hypot)

void sincos(double x, double *s, double *c) {
    *s = sin(x);
    *c = cos(x);
}

__attribute__((constructor)) static void told(void) { fprintf(stderr, "other mathematics library: every result is moved by one bit\n"); }
