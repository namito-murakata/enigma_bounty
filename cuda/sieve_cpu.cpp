// sieve_cpu.cpp — CPU-only version of GNFS sieve for validation/benchmarking
// Compile: g++ -O3 -std=c++17 sieve_cpu.cpp -o sieve_cpu

#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <chrono>
#include <string>

struct Relation {
    int64_t a;
    int64_t b;
};

static bool is_smooth(int64_t val, int32_t B) {
    if (val == 0) return false;
    if (val < 0) val = -val;
    for (int32_t p = 2; p <= B && (int64_t)p * p <= val; ++p) {
        while (val % p == 0) val /= p;
    }
    return val == 1 || val <= B;
}

int run_sieve(int64_t N, int64_t m,
              int32_t a0, int32_t a1, int32_t a2, int32_t a3,
              int32_t B, int32_t Ma, int32_t Mb,
              std::vector<Relation>& relations) {
    int count = 0;
    for (int b = 1; b <= Mb; ++b) {
        for (int a = -Ma; a <= Ma; ++a) {
            if (a == 0 && b == 0) continue;
            int64_t rat = (int64_t)a - (int64_t)b * m;
            if (rat == 0) continue;
            int64_t alg = (int64_t)a3 * a * a * a
                        + (int64_t)a2 * a * a * b
                        + (int64_t)a1 * a * b * b
                        + (int64_t)a0 * b * b * b;
            if (alg == 0) continue;
            if (!is_smooth(rat, B)) continue;
            if (!is_smooth(alg, B)) continue;
            relations.push_back({a, b});
            ++count;
        }
    }
    return count;
}

int main(int argc, char** argv) {
    int64_t N = 369111809831LL;
    int64_t m = 7173;
    int32_t a0 = 3677, a1 = 6569, a2 = 0, a3 = 1;
    int32_t B = 500, Ma = 200, Mb = 200;

    // Parse args
    for (int i = 1; i < argc; ++i) {
        if (std::string(argv[i]) == "--bits" && i + 1 < argc) {
            // Adjust parameters for different bit sizes (simplified)
            ++i;
        }
    }

    auto t0 = std::chrono::high_resolution_clock::now();
    std::vector<Relation> rels;
    rels.reserve(10000);
    int count = run_sieve(N, m, a0, a1, a2, a3, B, Ma, Mb, rels);
    auto t1 = std::chrono::high_resolution_clock::now();
    double elapsed = std::chrono::duration<double>(t1 - t0).count();

    printf("N = %ld (%d bits)\n", N, (int)log2((double)N) + 1);
    printf("Relations found: %d\n", count);
    printf("Time: %.4f s\n", elapsed);
    printf("Rate: %.0f pairs/s\n", (double)((2*Ma+1)*Mb) / elapsed);

    return 0;
}
