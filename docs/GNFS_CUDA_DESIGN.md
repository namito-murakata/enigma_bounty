# GNFS C++/CUDA Acceleration Design

## 1. Overview

This document outlines the design for accelerating the cubic GNFS (General Number Field Sieve) implementation using C++ and CUDA. The goal is to enable factoring of 100-bit+ RSA keys on GPU-equipped hardware.

## 2. Current Python Implementation Analysis

### 2.1 Bottlenecks (Profiled on 39-bit N, 0.29s total)

| Component | Time Share | Parallelizable | GPU Suitability |
|-----------|-----------|----------------|-----------------|
| Sieving (2D a×b loop) | ~60% | Yes (embarrassingly) | Excellent |
| Prime ideal valuation | ~20% | Yes (per-relation) | Good |
| Rational factorization | ~10% | Yes (per-relation) | Good |
| Matrix construction | ~5% | Partial | Moderate |
| Gaussian elimination (F2) | ~3% | Partial (Block Lanczos) | Good |
| Hensel lifting | ~2% | No (sequential) | Poor |
| QC primes | ~1% | Yes | Good |

### 2.2 chaosxyz Applicability Assessment

**Conclusion: chaosxyz is NOT directly applicable to GNFS acceleration.**

The chaosxyz algorithm (Keccak-256 based iterative hash chain) serves a completely different purpose:
- chaosxyz: Cryptographic PRNG / hash chain for kernel verification
- GNFS: Number-theoretic sieve requiring modular arithmetic, factorization, linear algebra

**Why chaosxyz doesn't help GNFS:**
1. **No modular arithmetic acceleration**: chaosxyz operates on 256-bit integers mod 2^256. GNFS needs arbitrary-precision modular arithmetic (p-adic valuations, polynomial evaluation mod p).
2. **No sieving primitive**: chaosxyz has no sieve, no smoothness testing, no factor base operations.
3. **Hash ≠ Factorization**: Keccak-256 is a one-way function. GNFS needs reversible operations (factorization, square roots).
4. **Different memory patterns**: chaosxyz is compute-bound (hash iterations). GNFS is memory-bound (sieve arrays, relation storage).

**Where chaosxyz COULD be used (peripheral):**
- Relation deduplication hashing (replace Python dict with Keccak-based hash table)
- Random seed generation for polynomial selection
- Verification checksums for relation data integrity

These are micro-optimizations, not algorithmic speedups.

## 3. C++/CUDA Architecture Design

### 3.1 Target Hardware
- **Minimum**: NVIDIA GPU with Compute Capability 7.0+ (Volta), 8GB VRAM
- **Recommended**: RTX 4090 (24GB) or A100 (40/80GB)
- **CPU**: Multi-core x86_64 for host-side orchestration

### 3.2 Module Structure

```
gnfs_cuda/
├── Makefile
├── src/
│   ├── main.cpp              # Host orchestration
│   ├── polynomial.cpp/h      # Polynomial selection & evaluation
│   ├── sieve.cu/h            # CUDA sieve kernel
│   ├── factor_base.cpp/h     # Prime ideal factor base
│   ├── valuation.cu/h        # Prime ideal valuation kernel
│   ├── matrix.cpp/h          # Sparse matrix over F2
│   ├── linalg.cu/h           # Block Lanczos on GPU
│   ├── hensel.cpp/h          # Hensel lifting (CPU)
│   └── bigint.cu/h          # Multi-precision arithmetic (GMP wrapper)
├── include/
│   └── gnfs_types.h          # Common types
└── tests/
    └── test_sieve.cu         # Unit tests
```

### 3.3 Key Design Decisions

#### A. Multi-Precision Arithmetic
- **Library**: GMP (GNU Multiple Precision) for host CPU
- **GPU**: Custom CUDA big-integer using 32-bit limbs
- **Rationale**: GMP has no native CUDA support. Need custom limb-based arithmetic for device code.
- **Alternative**: Use `__int128` for 128-bit, custom for larger

#### B. Sieve Design (CUDA Kernel)
```
Kernel: sieve_2d <<<grid, block>>>
  Input:  N (bigint), m (int), f_coeffs (int[4]), B (int), M_a (int), M_b (int)
  Output: relations[] (struct {a, b, rat_factors, alg_factors})

  Each thread handles one (a, b) pair:
    a = thread_id % (2*M_a+1) - M_a
    b = thread_id / (2*M_a+1) + 1
    rat = a - b*m
    alg = a3*a^3 + a2*a^2*b + a1*a*b^2 + a0*b^3
    // Smoothness test: trial division by factor base
    // If both rat and alg are B-smooth → record relation
```

**Memory**: Sieve array of size (2*M_a+1) × M_b. For M=200, that's 401×200 = 80K entries. Each entry needs factorization data (~1KB). Total ~80MB. Fits in VRAM.

#### C. Prime Ideal Valuation (CUDA Kernel)
```
Kernel: prime_ideal_valuation <<<grid, block>>>
  Input:  relations[] (a, b for each), prime_ideals[] (p, r for each)
  Output: valuation_matrix[] (uint8 per relation per prime ideal)

  Each thread handles one (relation, prime_ideal) pair:
    val = a - b * r
    exp = 0
    while (val % p == 0) { val /= p; exp++ }
    matrix[rel_idx * num_prime_ideals + pi_idx] = exp % 2
```

#### D. Linear Algebra (Block Lanczos on GPU)
- **Algorithm**: Block Lanczos over F2
- **Library**: cuSPARSE for sparse matrix operations + custom F2 kernels
- **Matrix size**: nrows × ncols where nrows = #primes + #prime_ideals + #qc_primes
  - For 100-bit N, B≈1000, nrows≈2000, ncols≈4000
  - Matrix: 2000×4000 bits = 1MB (sparse, much less)
- **GPU advantage**: Matrix-vector products are O(nnz) and highly parallel

#### E. Hensel Lifting (CPU, GMP)
- Sequential by nature (Newton iteration)
- Use GMP for big-integer arithmetic
- Only runs on nullspace vectors (~10-100 vectors)
- Time: negligible compared to sieving

### 3.4 Memory Management

| Buffer | Size (100-bit N) | Location |
|--------|-----------------|----------|
| Sieve relations | ~80MB | GPU |
| Prime ideal valuation matrix | ~1MB | GPU |
| Factor base | ~10KB | GPU (constant memory) |
| Polynomial coeffs | ~32 bytes | GPU (constant memory) |
| Nullspace vectors | ~100KB | CPU |
| Hensel working memory | ~1MB | CPU (GMP) |

### 3.5 Performance Estimates

| N size | Python (current) | C++ (CPU) | CUDA (GPU) | Speedup |
|--------|-----------------|-----------|------------|---------|
| 39-bit | 0.29s | ~0.01s | ~0.001s | 290x |
| 64-bit | ~10s (est.) | ~0.1s | ~0.01s | 1000x |
| 80-bit | ~100s (est.) | ~1s | ~0.1s | 1000x |
| 100-bit | ~1000s (est.) | ~10s | ~1s | 1000x |
| 128-bit | Infeasible | ~100s | ~10s | — |

**Note**: These are rough estimates. Actual performance depends on smoothness probability, matrix size, and GPU utilization.

## 4. Implementation Roadmap

### Phase 1: C++ Port (2-3 weeks)
1. Port polynomial selection and factor base
2. Implement multi-precision arithmetic (GMP wrapper)
3. Port sieve (CPU, single-threaded first)
4. Port prime ideal valuation
5. Port Gaussian elimination (F2)
6. Port Hensel lifting
7. Validate against Python (same results on 39-bit N)

### Phase 2: CUDA Sieve (1-2 weeks)
1. Implement CUDA sieve kernel
2. Implement CUDA prime ideal valuation kernel
3. Host-device memory management
4. Validate against C++ CPU (same relations)

### Phase 3: CUDA Linear Algebra (1-2 weeks)
1. Implement Block Lanczos over F2 on GPU
2. Sparse matrix operations with cuSPARSE
3. Validate against CPU elimination

### Phase 4: Optimization & Testing (1-2 weeks)
1. Profile and optimize memory transfers
2. Tune block/grid sizes
3. Test on 64-bit, 80-bit, 100-bit N
4. Benchmark against Python baseline

## 5. Dependencies

| Dependency | Version | Purpose |
|-----------|---------|---------|
| CUDA Toolkit | 12.x | GPU compilation |
| GMP | 6.3+ | Host-side big integers |
| CMake | 3.20+ | Build system |
| Google Test | 1.14+ | Unit testing |
| cuSPARSE | (bundled with CUDA) | Sparse linear algebra |

## 6. Environment Requirements

- **GPU**: NVIDIA with Compute Capability 7.0+
- **Driver**: NVIDIA driver 535+
- **OS**: Linux (Ubuntu 22.04 recommended)
- **RAM**: 16GB+ (for large N)
- **VRAM**: 8GB+ (16GB+ recommended for 100-bit+)

## 7. Risk Assessment

| Risk | Impact | Mitigation |
|------|--------|-----------|
| GMP not available on GPU | High | Custom limb-based arithmetic for device |
| Memory transfer bottleneck | Medium | Unified memory, async transfers |
| Matrix too large for VRAM | Medium | Block Lanczos with out-of-core support |
| Smoothness probability too low | High | Better polynomial selection (Kleinjung) |
| CUDA compilation complexity | Low | Use CMake with FindCUDA |

## 8. Comparison with chaosxyz

| Aspect | chaosxyz | GNFS CUDA |
|--------|----------|-----------|
| Algorithm | Keccak-256 hash chain | Number field sieve |
| Parallelism | None (sequential hash) | Embarrassingly parallel sieve |
| GPU suitability | Poor (hash-bound) | Excellent (sieve-bound) |
| Memory | Minimal | Large (sieve arrays) |
| Big integers | 256-bit fixed | Arbitrary precision |
| Primary operation | Hash | Modular arithmetic + factorization |

**Conclusion**: chaosxyz and GNFS are orthogonal. chaosxyz is a cryptographic verification tool; GNFS is a number-theoretic factoring algorithm. No algorithmic synergy exists between them.
