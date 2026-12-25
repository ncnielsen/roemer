// Reading and writing the binary files of fuka-export (little-endian).
#pragma once
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <string>

static inline void die(const std::string& m) {
    fprintf(stderr, "fuka-export: %s\n", m.c_str());
    exit(1);
}

static inline void put(FILE* f, const void* p, size_t bytes) {
    if (fwrite(p, 1, bytes, f) != bytes) die("write failed");
}

static inline void get(FILE* f, void* p, size_t bytes) {
    if (fread(p, 1, bytes, f) != bytes) die("read failed (truncated file?)");
}

static inline void put_string(FILE* f, const std::string& s) {
    uint64_t len = s.size();
    put(f, &len, 8);
    put(f, s.data(), len);
}
