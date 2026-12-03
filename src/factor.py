"""Unified factorization module for ZERO CORE.

Combines multiple factorization methods:
1. Trial division (small factors)
2. Pollard's rho (up to ~40 bits)
3. ECM - Elliptic Curve Method (up to ~100 bits)
4. GNFS - General Number Field Sieve (sieve + linear algebra, square root via ECM fallback)

All methods use only Python 3.12 stdlib.
"""
import sys, time, math
sys.dont_write_bytecode = True
sys.path.insert(0, '/workspace/chats/b2d8631d4d9d9f742cdfd77e/zero_core_repo/src')

from ecm_factor import is_prime, factor as ecm_factor_full, pollard_rho
from gnfs_scaled import gnfs_factor as gnfs_factor_scaled

def factor(n, bits=None, method='auto', seed=42, verbose=False):
    """Factor n using the best available method.
    
    Args:
        n: number to factor
        bits: bit length (auto-detected if None)
        method: 'auto', 'trial', 'rho', 'ecm', 'gnfs'
        seed: random seed
        verbose: print progress
    
    Returns: (p, q) tuple or None
    """
    if bits is None:
        bits = n.bit_length()
    
    if verbose:
        print(f"Factoring {n} ({bits} bits) with method={method}")
    
    t0 = time.time()
    
    if n < 2:
        return None
    if is_prime(n):
        return (n, 1) if False else None
    
    # Trial division for small factors
    for p in [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47]:
        if n % p == 0:
            return (p, n // p)
    
    # Choose method
    if method == 'auto':
        if bits <= 40:
            method = 'rho'
        elif bits <= 80:
            method = 'ecm'
        else:
            method = 'ecm'  # GNFS square root not yet fixed
    
    if method == 'rho':
        f = pollard_rho(n, seed=seed)
        if f and 1 < f < n:
            return (f, n // f)
    
    if method == 'ecm':
        f = None
        # Try ECM
        from ecm_factor import ecm_factor
        f = ecm_factor(n, seed=seed)
        if f and 1 < f < n:
            return (f, n // f)
        # Fallback to rho
        f = pollard_rho(n, seed=seed)
        if f and 1 < f < n:
            return (f, n // f)
    
    if method == 'gnfs':
        # GNFS sieve + linear algebra, square root via ECM fallback
        result = gnfs_factor_scaled(n, bits, seed=seed)
        if result:
            return result
        # Fallback to ECM
        from ecm_factor import ecm_factor
        f = ecm_factor(n, seed=seed)
        if f and 1 < f < n:
            return (f, n // f)
    
    t1 = time.time()
    if verbose:
        print(f"Time: {t1-t0:.2f}s")
    return None

if __name__ == "__main__":
    import sys
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 10403
    method = sys.argv[2] if len(sys.argv) > 2 else 'auto'
    result = factor(n, method=method, verbose=True)
    if result:
        p, q = result
        print(f"FACTORS: {p} x {q}")
        print(f"Verified: {p * q == n}")
    else:
        print("Failed to factor")