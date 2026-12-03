"""Elliptic Curve Method (ECM) for integer factorization.

ECM is the best method for finding medium-sized factors (up to ~100 bits).
It uses elliptic curves over Z/nZ to find factors of n.

Algorithm:
1. Choose a random elliptic curve E: y^2 = x^3 + ax + b mod n
2. Choose a random point P on E
3. Compute k*P for k = lcm(1, 2, ..., B) (smooth number)
4. If a factor is found during point addition (gcd of denominator, n) > 1, return it
5. Repeat with different curves

This implementation uses only Python stdlib.
"""
import sys, random, math
sys.dont_write_bytecode = True

def is_prime(n):
    if n < 2: return False
    if n < 4: return True
    if n % 2 == 0: return False
    d = n - 1; r = 0
    while d % 2 == 0: d //= 2; r += 1
    for a in [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37]:
        if a >= n: continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1: continue
        for _ in range(r - 1):
            x = x * x % n
            if x == n - 1: break
        else: return False
    return True

def gcd(a, b):
    while b: a, b = b, a % b
    return abs(a)

def ec_add(P, Q, a, n):
    """Add two points on elliptic curve y^2 = x^3 + ax + b mod n."""
    if P is None: return Q
    if Q is None: return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2 and (y1 + y2) % n == 0:
        return None  # point at infinity
    if P == Q:
        # doubling
        num = (3 * x1 * x1 + a) % n
        den = (2 * y1) % n
    else:
        num = (y2 - y1) % n
        den = (x2 - x1) % n
    g = gcd(den, n)
    if g > 1 and g < n:
        return ('factor', g)
    if g == n:
        return None  # degenerate
    try:
        inv_den = pow(den, -1, n)
    except ValueError:
        g = gcd(den, n)
        if 1 < g < n:
            return ('factor', g)
        return None
    slope = (num * inv_den) % n
    x3 = (slope * slope - x1 - x2) % n
    y3 = (slope * (x1 - x3) - y1) % n
    return (x3, y3)

def ec_mul(k, P, a, n):
    """Scalar multiplication k*P on elliptic curve."""
    R = None
    Q = P
    while k > 0:
        if k & 1:
            R = ec_add(R, Q, a, n)
            if isinstance(R, tuple) and R and R[0] == 'factor':
                return R
        Q = ec_add(Q, Q, a, n)
        if isinstance(Q, tuple) and Q and Q[0] == 'factor':
            return Q
        k >>= 1
    return R

def ecm_factor(n, B1=10000, B2=100000, max_curves=100, seed=42):
    """Factor n using ECM. Returns a factor or None."""
    random.seed(seed)
    if n % 2 == 0: return 2
    if is_prime(n): return n
    
    # Trial division first
    for p in [3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47]:
        if n % p == 0: return p
    
    # Precompute smooth number: lcm(1..B1)
    # Use product of prime powers
    smooth = 1
    for p in range(2, B1 + 1):
        if is_prime(p):
            pk = p
            while pk * p <= B1:
                pk *= p
            smooth *= pk
    
    for curve_idx in range(max_curves):
        # Random curve
        a = random.randrange(1, n)
        b = random.randrange(1, n)
        # Ensure non-singular: 4a^3 + 27b^2 not divisible by n
        disc = (4 * a * a * a + 27 * b * b) % n
        if disc == 0: continue
        # Random point
        x = random.randrange(1, n)
        # Find y such that y^2 = x^3 + ax + b mod n (if exists)
        rhs = (x * x * x + a * x + b) % n
        # Try to find sqrt (may fail; skip if no sqrt)
        # Use Tonelli-Shanks for prime factors, but n is composite
        # Just pick x and compute y via random search
        y = None
        for _ in range(10):
            y_candidate = random.randrange(1, n)
            if (y_candidate * y_candidate) % n == rhs:
                y = y_candidate
                break
        if y is None: continue
        
        P = (x, y)
        result = ec_mul(smooth, P, a, n)
        if isinstance(result, tuple) and len(result) == 2 and result[0] == 'factor':
            f = result[1]
            if 1 < f < n:
                return f
        # Check if we found infinity (implies factor)
    
    return None

def factor(n, seed=42):
    """Factor n completely using ECM + trial division."""
    if n < 2: return []
    if is_prime(n): return [n]
    factors = []
    # Trial division
    d = 2
    while d * d <= n and d < 10000:
        while n % d == 0:
            factors.append(d)
            n //= d
        d += 1 if d == 2 else 2
    if n == 1: return factors
    if is_prime(n):
        factors.append(n)
        return factors
    # ECM
    f = ecm_factor(n, seed=seed)
    if f and 1 < f < n:
        factors.extend(factor(f, seed=seed+1))
        factors.extend(factor(n // f, seed=seed+2))
    else:
        # Fallback: Pollard's rho
        f = pollard_rho(n, seed=seed)
        if f and 1 < f < n:
            factors.extend(factor(f, seed=seed+1))
            factors.extend(factor(n // f, seed=seed+2))
        else:
            factors.append(n)
    return factors

def pollard_rho(n, seed=42):
    """Pollard's rho for fallback."""
    random.seed(seed)
    if n % 2 == 0: return 2
    while True:
        c = random.randrange(1, n)
        f = lambda x: (x * x + c) % n
        x = random.randrange(2, n)
        y = x
        d = 1
        while d == 1:
            x = f(x)
            y = f(f(y))
            d = gcd(abs(x - y), n)
        if d != n:
            return d

if __name__ == "__main__":
    import sys
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 10403
    print(f"Factoring {n} ({n.bit_length()} bits)")
    t0 = __import__('time').time()
    fs = factor(n)
    t1 = __import__('time').time()
    print(f"Factors: {fs}")
    print(f"Verified: {math.prod(fs) == n}")
    print(f"Time: {t1-t0:.2f}s")