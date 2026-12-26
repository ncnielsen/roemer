// A number that remembers how it was made: `#define double Num` after this header turns the text of a kernel into a program that gives,
// for each result, a hash of the operations that lead to it (the same hash as src/tape.rs gives the recorded Rust text). Comparisons
// are decided by the value of one example, so one run covers all numbers that take the same branches.
#pragma once
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
struct Num {
    uint64_t a, b; double v; bool k;
    Num() : a(0), b(0), v(NAN), k(false) {}
    Num(double x) : v(x), k(true) { uint64_t w; std::memcpy(&w, &x, 8); set(0, w); }
    Num(int x) : Num((double)x) {}
    Num(long x) : Num((double)x) {}
    static uint64_t mix(uint64_t h, const uint64_t* w) {
        for (int i = 0; i < 6; i++) { h ^= w[i]; h *= 0xBF58476D1CE4E5B9ULL; h ^= h >> 29; h *= 0x94D049BB133111EBULL; h ^= h >> 32; }
        return h;
    }
    void set(uint64_t op, uint64_t x0, uint64_t x1 = 0, uint64_t y0 = 0, uint64_t y1 = 0) {
        const uint64_t w[6] = {x0, x1, y0, y1, 0, 0};
        a = mix(op * 0x9E3779B97F4A7C15ULL + 1, w); b = mix(op * 0xD6E8FEB86659FD93ULL + 2, w);
    }
    static Num arg(const char* s, double v) { uint64_t h = 0xCBF29CE484222325ULL; for (; *s; s++) { h ^= (unsigned char)*s; h *= 0x100000001B3ULL; } Num r; r.v = v; r.set(1, h); return r; }
    static Num load(int f, int x, int y, int z, double v) { Num r; r.v = v; r.set(2, f, ((x + 8) * 256 + y + 8) * 256 + z + 8); return r; }
};
static inline bool is(const Num& x, double c) { return x.k && x.v == c && std::signbit(x.v) == std::signbit(c); }
static inline Num two(int op, Num x, Num y, double v, bool commutes) {
    if (x.k && y.k) return Num(v);
    if (commutes && (y.a < x.a || (y.a == x.a && y.b < x.b))) { Num t = x; x = y; y = t; }
    Num r; r.v = v; r.set(op, x.a, x.b, y.a, y.b); return r;
}
static inline Num one(int op, Num x, double v) { if (x.k) return Num(v); Num r; r.v = v; r.set(op, x.a, x.b); return r; }
static inline Num operator+(Num x, Num y) { if (is(x, -0.0)) return y; if (is(y, -0.0)) return x; return two(3, x, y, x.v + y.v, true); }
static inline Num operator-(Num x, Num y) { if (is(y, 0.0)) return x; return two(4, x, y, x.v - y.v, false); }
static inline Num operator*(Num x, Num y) { if (is(x, 1.0)) return y; if (is(y, 1.0)) return x; return two(5, x, y, x.v * y.v, true); }
static inline Num operator/(Num x, Num y) { if (is(y, 1.0)) return x; return two(6, x, y, x.v / y.v, false); }
static inline Num operator-(Num x) { return one(7, x, -x.v); }
static inline Num& operator+=(Num& x, Num y) { return x = x + y; }
static inline Num& operator-=(Num& x, Num y) { return x = x - y; }
static inline Num& operator*=(Num& x, Num y) { return x = x * y; }
static inline Num& operator/=(Num& x, Num y) { return x = x / y; }
static inline Num rec_sqrt(Num x) { return one(8, x, std::sqrt(x.v)); }
static inline Num rec_fabs(Num x) { return one(9, x, std::fabs(x.v)); }
static inline Num rec_fmax(Num x, Num y) { return two(10, x, y, std::fmax(x.v, y.v), false); }
static inline Num rec_fmin(Num x, Num y) { return two(11, x, y, std::fmin(x.v, y.v), false); }
static inline Num rec_ln(Num x) { return one(12, x, std::log(x.v)); }
static inline Num rec_pow(Num x, Num y) { return two(13, x, y, std::pow(x.v, y.v), false); }
static inline bool operator<(Num x, Num y) { return x.v < y.v; }
static inline bool operator>(Num x, Num y) { return x.v > y.v; }
static inline bool operator<=(Num x, Num y) { return x.v <= y.v; }
static inline bool operator>=(Num x, Num y) { return x.v >= y.v; }
static inline bool operator==(Num x, Num y) { return x.v == y.v; }
static inline bool operator!=(Num x, Num y) { return x.v != y.v; }
