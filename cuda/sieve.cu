// sieve.cu — CUDA sieve kernel for GNFS relation collection
// Compile: nvcc -O3 -arch=sm_70 sieve.cu -o sieve

#include <cuda_runtime.h>
#include <cstdint>
#include <cstdio>

// Relation structure (matches Python output)
struct Relation {
    int64_t a;
    int64_t b;
    // Factor exponents stored separately
};

// Constants (set by host)
__constant__ int64_t d_N;          // N (as 64-bit for small N, use bigint for larger)
__constant__ int64_t d_m;          // m = round(N^(1/3))
__constant__ int32_t d_a0, d_a1, d_a2, d_a3;  // polynomial coeffs (low-to-high)
__constant__ int32_t d_B;          // smoothness bound
__constant__ int32_t d_Ma, d_Mb;   // sieve ranges

// Device function: trial division smoothness test
__device__ bool is_smooth(int64_t val, int32_t B) {
    if (val == 0) return false;
    if (val < 0) val = -val;
    // Trial division by small primes up to B
    // (In production, use precomputed prime list in constant memory)
    for (int32_t p = 2; p <= B && p * p <= val; ++p) {
        while (val % p == 0) val /= p;
    }
    return val == 1 || val <= B;
}

// Sieve kernel: each thread handles one (a, b) pair
__global__ void sieve_kernel(
    Relation* relations,
    int32_t* count,
    int32_t max_relations
) {
    int idx = blockIdx.x * blockDim.x + threadIdx.x;
    int total = (2 * d_Ma + 1) * d_Mb;
    if (idx >= total) return;

    int a = idx % (2 * d_Ma + 1) - d_Ma;
    int b = idx / (2 * d_Ma + 1) + 1;
    if (a == 0 && b == 0) return;

    // Rational side: rat = a - b*m
    int64_t rat = (int64_t)a - (int64_t)b * d_m;
    if (rat == 0) return;

    // Algebraic side: alg = a3*a^3 + a2*a^2*b + a1*a*b^2 + a0*b^3
    int64_t alg = (int64_t)d_a3 * a * a * a
                + (int64_t)d_a2 * a * a * b
                + (int64_t)d_a1 * a * b * b
                + (int64_t)d_a0 * b * b * b;
    if (alg == 0) return;

    // Smoothness test both sides
    if (!is_smooth(rat, d_B)) return;
    if (!is_smooth(alg, d_B)) return;

    // Record relation
    int pos = atomicAdd(count, 1);
    if (pos < max_relations) {
        relations[pos].a = a;
        relations[pos].b = b;
    }
}

// Host wrapper
extern "C" int run_sieve(
    int64_t N, int64_t m,
    int32_t a0, int32_t a1, int32_t a2, int32_t a3,
    int32_t B, int32_t Ma, int32_t Mb,
    Relation* h_relations, int32_t max_relations
) {
    // Copy constants to device
    cudaMemcpyToSymbol(d_N, &N, sizeof(int64_t));
    cudaMemcpyToSymbol(d_m, &m, sizeof(int64_t));
    cudaMemcpyToSymbol(d_a0, &a0, sizeof(int32_t));
    cudaMemcpyToSymbol(d_a1, &a1, sizeof(int32_t));
    cudaMemcpyToSymbol(d_a2, &a2, sizeof(int32_t));
    cudaMemcpyToSymbol(d_a3, &a3, sizeof(int32_t));
    cudaMemcpyToSymbol(d_B, &B, sizeof(int32_t));
    cudaMemcpyToSymbol(d_Ma, &Ma, sizeof(int32_t));
    cudaMemcpyToSymbol(d_Mb, &Mb, sizeof(int32_t));

    // Allocate device memory
    Relation* d_relations;
    int32_t* d_count;
    cudaMalloc(&d_relations, max_relations * sizeof(Relation));
    cudaMalloc(&d_count, sizeof(int32_t));
    cudaMemset(d_count, 0, sizeof(int32_t));

    // Launch kernel
    int total = (2 * Ma + 1) * Mb;
    int blockSize = 256;
    int gridSize = (total + blockSize - 1) / blockSize;
    sieve_kernel<<<gridSize, blockSize>>>(d_relations, d_count, max_relations);

    // Copy results back
    int32_t h_count;
    cudaMemcpy(&h_count, d_count, sizeof(int32_t), cudaMemcpyDeviceToHost);
    if (h_count > max_relations) h_count = max_relations;
    cudaMemcpy(h_relations, d_relations, h_count * sizeof(Relation), cudaMemcpyDeviceToHost);

    // Cleanup
    cudaFree(d_relations);
    cudaFree(d_count);

    return h_count;
}

int main() {
    // Test: 39-bit N
    int64_t N = 369111809831LL;
    int64_t m = 7173;
    int32_t a0 = 3677, a1 = 6569, a2 = 0, a3 = 1;
    int32_t B = 500, Ma = 200, Mb = 200;

    Relation* rels = new Relation[10000];
    int count = run_sieve(N, m, a0, a1, a2, a3, B, Ma, Mb, rels, 10000);
    printf("Found %d relations\n", count);

    delete[] rels;
    return 0;
}
