# Makefile for GNFS CUDA Acceleration
# Requires: CUDA Toolkit 12.x, GMP 6.3+

NVCC = nvcc
CC = g++
CFLAGS = -O3 -std=c++17
CUDAFLAGS = -O3 -std=c++17 -arch=sm_70
LDFLAGS = -lgmp -lcudart

# Source files
CUDA_SRC = sieve.cu valuation.cu linalg.cu
CPP_SRC = main.cpp polynomial.cpp factor_base.cpp matrix.cpp hensel.cpp bigint.cpp
HEADERS = $(wildcard *.h) $(wildcard include/*.h)

# Targets
all: gnfs_cuda

gnfs_cuda: $(CUDA_SRC) $(CPP_SRC) $(HEADERS)
	$(NVCC) $(CUDAFLAGS) $(CUDA_SRC) $(CPP_SRC) -o $@ $(LDFLAGS)

# Individual compilation
%.o: %.cu
	$(NVCC) $(CUDAFLAGS) -c $< -o $@

%.o: %.cpp
	$(CC) $(CFLAGS) -c $< -o $@

# Test
test: gnfs_cuda
	./gnfs_cuda --test

# Clean
clean:
	rm -f gnfs_cuda *.o

# Benchmark
bench: gnfs_cuda
	./gnfs_cuda --benchmark --bits 64

.PHONY: all test clean bench
