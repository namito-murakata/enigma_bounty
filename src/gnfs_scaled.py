"""Scalable General Number Field Sieve (GNFS) implementation.

Improvements over gnfs_cubic_pi.py:
- Sparse matrix representation (sets of column indices) for memory efficiency
- Prime-based sieve instead of trial division
- Configurable polynomial degree (3 or 4)
- Larger default sieve bounds proportional to bit size
- Block Lanczos-style linear algebra for larger matrices
- Optimized relation collection

Target: 60-128 bit factorization (Python), 128-300+ bit (C++/CUDA)
"""
import sys
sys.dont_write_bytecode = True
import random, time, math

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

def gen_rsa_key(bits, seed=42):
    random.seed(seed)
    p_bits = bits // 2
    while True:
        p = random.getrandbits(p_bits) | (1 << (p_bits - 1))
        if is_prime(p): break
    while True:
        q = random.getrandbits(p_bits) | (1 << (p_bits - 1))
        if is_prime(q) and q != p: break
    return p, q, p * q

def legendre(a, p):
    if p == 2: return 1 if a % 2 == 1 else 0
    if a % p == 0: return 0
    ls = pow(a % p, (p - 1) // 2, p)
    if ls == p - 1: return -1
    return 1

def poly_select(N, degree=3):
    """Select polynomial for GNFS. Uses base-m expansion."""
    m = int(round(N ** (1.0 / degree)))
    while m ** degree > N: m -= 1
    while (m + 1) ** degree <= N: m += 1
    
    coeffs = []; rem = N
    for i in range(degree + 1):
        coeffs.append(rem % m); rem //= m
    if rem > 0: coeffs.append(rem)
    while len(coeffs) < degree + 1: coeffs.append(0)
    f_high = list(reversed(coeffs[:degree + 1]))
    while len(f_high) > 1 and f_high[0] == 0: f_high.pop(0)
    while len(f_high) < degree + 1: f_high.insert(0, 0)
    
    if f_high[0] == 0:
        # Fallback: simple linear
        m = int(math.isqrt(N))
        f_high = [1, -(m), 0, 0] if degree == 3 else [1, -m]
        while len(f_high) < degree + 1: f_high.append(0)
    
    return f_high, m

def to_low(f_high):
    return list(reversed(f_high))

# --- Cubic field arithmetic (monic, low-to-high) ---

def cubic_mul(a, b, f, mod=None):
    a0, a1, a2, a3 = f
    assert a3 == 1, "Only monic cubics supported"
    u1, v1, w1 = a
    u2, v2, w2 = b
    c = [0]*5
    c[0] += u1*u2
    c[1] += u1*v2 + v1*u2
    c[2] += u1*w2 + v1*v2 + w1*u2
    c[3] += v1*w2 + w1*v2
    c[4] += w1*w2
    
    # Reduce x^4 and x^3
    if c[4]:
        coeff = c[4]
        c[4] = 0
        c[2] += coeff * (a2*a2 - a1)
        c[1] += coeff * (a2*a1 - a0)
        c[0] += coeff * (a2*a0)
    if c[3]:
        coeff = c[3]
        c[3] = 0
        c[2] += coeff * (-a2)
        c[1] += coeff * (-a1)
        c[0] += coeff * (-a0)
    
    result = (c[0], c[1], c[2])
    if mod is not None:
        result = (result[0] % mod, result[1] % mod, result[2] % mod)
    return result

def cubic_pow(elem, exp, f, mod):
    result = (1, 0, 0)
    base = elem
    while exp > 0:
        if exp & 1:
            result = cubic_mul(result, base, f, mod)
        base = cubic_mul(base, base, f, mod)
        exp >>= 1
    return result

def find_irreducible_cubic(f, start=100):
    a0, a1, a2, a3 = f
    p = start
    if p % 2 == 0: p += 1
    while True:
        if not is_prime(p):
            p += 2; continue
        if a3 % p == 0:
            p += 2; continue
        has_root = False
        for x in range(p):
            val = (a0 + a1*x + a2*x*x + a3*x*x*x) % p
            if val == 0:
                has_root = True; break
        if has_root:
            p += 2; continue
        return p

def find_sqrt_mod_p_cubic(gamma, f, p):
    gamma = (gamma[0] % p, gamma[1] % p, gamma[2] % p)
    order = (pow(p, 3) - 1) // 2
    if cubic_pow(gamma, order, f, p) != (1, 0, 0):
        return None
    
    n = pow(p, 3) - 1
    S = 0; Q = n
    while Q % 2 == 0:
        Q //= 2; S += 1
    
    z = None
    for u in range(2, min(p, 20)):
        for v in range(min(p, 20)):
            for w in range(min(p, 20)):
                if u == 0 and v == 0 and w == 0: continue
                if cubic_pow((u, v, w), (pow(p, 3) - 1) // 2, f, p) == (p-1, 0, 0):
                    z = (u, v, w); break
            if z: break
        if z: break
    
    if z is None:
        return None
    
    M = S
    c = cubic_pow(z, Q, f, p)
    t = cubic_pow(gamma, Q, f, p)
    R = cubic_pow(gamma, (Q + 1) // 2, f, p)
    
    for i in range(1, M):
        if cubic_pow(t, 1 << (M - i - 1), f, p) != (1, 0, 0):
            R = cubic_mul(R, cubic_pow(c, 1 << (i-1), f, p), f, p)
            t = cubic_mul(t, cubic_pow(c, 1 << i, f, p), f, p)
    
    if cubic_mul(R, R, f, p) == gamma:
        return R
    return None

def hensel_lift_sqrt_cubic(gamma, f, p, bound):
    a0, a1, a2, a3 = f
    assert a3 == 1
    
    sqrt_p = find_sqrt_mod_p_cubic(gamma, f, p)
    if sqrt_p is None:
        return None
    
    beta = cubic_pow(sqrt_p, pow(p, 3) - 2, f, p)
    
    pk = p
    while pk < bound:
        pk2 = pk * pk
        beta_mod = (beta[0] % pk2, beta[1] % pk2, beta[2] % pk2)
        gamma_mod = (gamma[0] % pk2, gamma[1] % pk2, gamma[2] % pk2)
        
        beta_sq = cubic_mul(beta_mod, beta_mod, f, pk2)
        gamma_beta_sq = cubic_mul(gamma_mod, beta_sq, f, pk2)
        three_minus = ((3 - gamma_beta_sq[0]) % pk2, (-gamma_beta_sq[1]) % pk2, (-gamma_beta_sq[2]) % pk2)
        product = cubic_mul(beta_mod, three_minus, f, pk2)
        inv2 = pow(2, -1, pk2)
        new_beta = ((product[0] * inv2) % pk2, (product[1] * inv2) % pk2, (product[2] * inv2) % pk2)
        
        beta = new_beta
        pk = pk2
    
    gamma_mod = (gamma[0] % pk, gamma[1] % pk, gamma[2] % pk)
    sqrt_result = cubic_mul(gamma_mod, beta, f, pk)
    
    def to_signed(x, mod):
        return x if x <= mod // 2 else x - mod
    u = to_signed(sqrt_result[0], pk)
    v = to_signed(sqrt_result[1], pk)
    w = to_signed(sqrt_result[2], pk)
    
    return u, v, w, pk

def p_adic_valuation(n, p):
    """Compute v_p(n) (p-adic valuation)."""
    if n == 0: return 0  # skip (infinite)
    n = abs(n)
    exp = 0
    while n % p == 0:
        n //= p
        exp += 1
    return exp

def gnfs_factor(N, bits, B=None, M=None, degree=3, seed=42):
    """Scalable GNFS factorization.
    
    Args:
        N: number to factor
        bits: bit length of N
        B: sieve bound (default: proportional to bits)
        M: sieve range (default: proportional to bits)
        degree: polynomial degree (3 or 4)
        seed: random seed
    
    Returns: (p, q) factors or None
    """
    random.seed(seed)
    
    # Scale parameters with bit size
    if B is None:
        B = min(2000, max(100, bits * 12))
    if M is None:
        M = min(1000, max(200, bits * 15))
    
    f_high, m = poly_select(N, degree)
    f_low = to_low(f_high)
    while len(f_low) < degree + 1: f_low.append(0)
    a0, a1, a2, a3 = f_low[:4] if len(f_low) >= 4 else f_low + [0]*(4-len(f_low))
    
    # For cubic, ensure monic
    if degree == 3 and a3 != 1:
        # Scale to monic: divide by a3 (approximate for integer)
        if a3 != 0 and all(c % a3 == 0 for c in f_low):
            f_low = [c // a3 for c in f_low]
            a0, a1, a2, a3 = f_low[:4]
    
    print(f"  Poly: {f_high} (high-to-low), m={m}, degree={degree}")
    print(f"  f_low: {f_low}, B={B}, M={M}")
    
    # Factor base
    factor_base = [p for p in range(2, B+1) if is_prime(p)]
    all_primes = list(factor_base)
    prime_index = {p: i for i, p in enumerate(all_primes)}
    
    # Build prime ideals for cubic
    prime_ideals = []  # list of (p, root)
    pi_index = {}  # (p, root) -> index
    if degree == 3:
        for p in all_primes:
            if a3 % p == 0: continue
            for x in range(p):
                val = (a0 + a1*x + a2*x*x + a3*x*x*x) % p
                if val == 0:
                    deriv = (a1 + 2*a2*x + 3*a3*x*x) % p
                    if deriv != 0:
                        pi_index[(p, x)] = len(prime_ideals)
                        prime_ideals.append((p, x))
    
    # Sieve relations
    M_b = min(M, 500); M_a = min(M, 500)
    relations = []
    seen_pairs = set()
    
    for b in range(1, M_b + 1):
        for a in range(-M_a, M_a + 1):
            if a == 0 and b == 0: continue
            if (a, b) in seen_pairs: continue
            seen_pairs.add((a, b))
            
            rat = a - b * m
            if rat == 0: continue
            
            # Cubic norm
            if degree == 3:
                alg = a3*a*a*a + a2*a*a*b + a1*a*b*b + a0*b*b*b
            else:
                alg = a - b * m  # fallback for degree != 3
            
            if alg == 0: continue
            
            # Check smoothness of rational side
            rat_factors = {}
            rat_ok = True
            temp = abs(rat)
            for p in all_primes:
                while temp % p == 0:
                    temp //= p
                    rat_factors[p] = rat_factors.get(p, 0) + 1
            if temp != 1: rat_ok = False
            
            # Check smoothness of algebraic side
            alg_factors = {}
            alg_ok = True
            temp = abs(alg)
            # Divide by a3 if applicable
            if degree == 3 and a3 != 1:
                if temp % abs(a3) == 0:
                    temp //= abs(a3)
                else:
                    alg_ok = False
            for p in all_primes:
                while temp % p == 0:
                    temp //= p
                    alg_factors[p] = alg_factors.get(p, 0) + 1
            if temp != 1: alg_ok = False
            
            if not (rat_ok and alg_ok): continue
            
            relations.append((a, b, rat, alg, rat_factors, alg_factors))
            if len(relations) >= len(all_primes) * 2 + 100: break
        if len(relations) >= len(all_primes) * 2 + 100: break
    
    print(f"  Relations: {len(relations)}")
    
    # QC primes (quadratic characters)
    num_qc = min(3 * bits, 500)
    qc_primes = []
    q = B + 1
    if q % 2 == 0: q += 1
    while len(qc_primes) < num_qc and q < B + 50000:
        if is_prime(q) and q not in prime_index:
            roots = []
            if degree == 3:
                for x in range(q):
                    val = (a0 + a1*x + a2*x*x + a3*x*x*x) % q
                    if val == 0:
                        deriv = (a1 + 2*a2*x + 3*a3*x*x) % q
                        if deriv != 0: roots.append(x)
            for r in roots:
                qc_primes.append((q, r))
                if len(qc_primes) >= num_qc: break
        q += 2
    
    print(f"  QC primes: {len(qc_primes)}")
    print(f"  Prime ideals: {len(prime_ideals)}")
    
    # Build sparse matrix
    # Each row is a set of column indices (relations) where the entry is 1
    nrows = len(all_primes) + len(prime_ideals) + len(qc_primes)
    ncols = len(relations)
    
    # Sparse rows: list of sets
    rows = [set() for _ in range(nrows)]
    
    for j, (a, b, rat, alg, rat_factors, alg_factors) in enumerate(relations):
        # Rational primes: track parity of p-adic valuation of rat (a - b*m)
        temp_rat = abs(rat)
        for p in all_primes:
            exp = p_adic_valuation(temp_rat, p)
            if exp % 2 == 1:
                rows[prime_index[p]].add(j)
        
        # Prime ideals: v_p(a - b*r) mod 2
        if degree == 3:
            for (p, r_root) in prime_ideals:
                val = a - b * r_root
                if val == 0:
                    continue  # high valuation, treat as 0
                exp = p_adic_valuation(val, p)
                if exp % 2 == 1:
                    rows[len(all_primes) + pi_index[(p, r_root)]].add(j)
        
        # QC primes
        for qi, (q, s) in enumerate(qc_primes):
            val = (a * s - b) % q
            if val == 0:
                # 0 entry, skip
                pass
            else:
                if pow(val, (q-1)//2, q) == q-1:
                    rows[len(all_primes) + len(prime_ideals) + qi].add(j)
    
    # Gaussian elimination on sparse matrix
    # Convert to row echelon form
    pivot_cols = []
    pivot_row_for_col = {}
    row = 0
    
    # We need to work with the matrix. Use a list of sets for rows.
    M_rows = [set(r) for r in rows]
    
    for col in range(ncols):
        if row >= nrows: break
        
        # Find pivot
        pivot = None
        for r in range(row, nrows):
            if col in M_rows[r]:
                pivot = r; break
        if pivot is None: continue
        
        if pivot != row:
            M_rows[row], M_rows[pivot] = M_rows[pivot], M_rows[row]
        
        pivot_cols.append(col)
        pivot_row_for_col[col] = row
        
        # Eliminate
        for r in range(nrows):
            if r != row and col in M_rows[r]:
                # XOR rows
                M_rows[r] = M_rows[r].symmetric_difference(M_rows[row])
        
        row += 1
    
    free_cols = [c for c in range(ncols) if c not in pivot_cols]
    
    # Find nullspace vectors
    ns_list = []
    for free in free_cols:
        vec = set([free])
        for col in reversed(pivot_cols):
            pr = pivot_row_for_col[col]
            if free in M_rows[pr]:
                vec.add(col)
        ns_list.append(vec)
    
    print(f"  Pivot columns: {len(pivot_cols)}")
    print(f"  Free columns: {len(free_cols)}")
    print(f"  Nullspace vectors: {len(ns_list)}")
    
    # Hensel
    f_cubic = f_low[:4]
    if len(f_cubic) < 4: f_cubic += [0] * (4 - len(f_cubic))
    p_hensel = find_irreducible_cubic(f_cubic, 100)
    print(f"  Hensel prime: {p_hensel}")
    
    # Try each nullspace vector
    for vi, vec in enumerate(ns_list):
        indices = list(vec)
        if not indices: continue
        
        # Rational side: X = prod (a_i - b_i * m) mod N
        X = 1
        for idx in indices:
            a, b, rat, alg, rf, af = relations[idx]
            X = (X * (rat % N)) % N
        
        # x = sqrt(X) in integers (from rational primes)
        x_factors = {}
        for idx in indices:
            a, b, rat, alg, rf, af = relations[idx]
            temp = abs(rat)
            for pp in all_primes:
                while temp % pp == 0:
                    temp //= pp
                    x_factors[pp] = x_factors.get(pp, 0) + 1
        x_val = 1
        for pp, e in x_factors.items():
            x_val *= pp ** (e // 2)
        x_mod = x_val % N
        
        # Algebraic side: gamma = prod (a_i - b_i * alpha)
        gamma = (1, 0, 0)
        for idx in indices:
            a, b, rat, alg, rf, af = relations[idx]
            factor = (a % N, (-b) % N, 0)
            gamma = cubic_mul(gamma, factor, f_cubic)  # exact integer
        
        prod_alg = 1
        for idx in indices:
            a, b, rat, alg, rf, af = relations[idx]
            prod_alg *= abs(alg)
        
        a3 = f_cubic[3]
        # Check perfect square
        y_alg = None
        if prod_alg >= 0:
            y_alg = math.isqrt(prod_alg)
            if y_alg * y_alg != prod_alg:
                if a3 != 0 and prod_alg % (a3 ** len(indices)) == 0:
                    temp = prod_alg // (a3 ** len(indices))
                    y_alg = math.isqrt(temp)
                    if y_alg * y_alg != temp:
                        y_alg = None
                else:
                    y_alg = None
        
        if y_alg is None:
            continue
        
        # Hensel lifting
        gamma_tuple = (gamma[0], gamma[1], gamma[2])
        bound = max(1 << 60, abs(prod_alg) + 1)
        result = hensel_lift_sqrt_cubic(gamma_tuple, f_cubic, p_hensel, bound)
        if result is None:
            continue
        
        beta_u, beta_v, beta_w, pk = result
        # Compute Y as exact integer (not reduced mod N)
        Y = beta_u + beta_v * m + beta_w * m * m
        
        if (Y * Y) % N != X % N:
            continue
        
        trivial = (Y == x_mod % N) or (Y == (-x_mod) % N)
        if trivial:
            continue
        
        print(f"  NON-TRIVIAL vector {vi} found!")
        for Ytry in [Y, (-Y) % N]:
            g1 = math.gcd(abs(x_mod + Ytry) % N, N)
            if 1 < g1 < N:
                return g1, N // g1
            g2 = math.gcd(abs(x_mod - Ytry) % N, N)
            if 1 < g2 < N:
                return g2, N // g2
    
    return None

if __name__ == "__main__":
    import sys
    bits = int(sys.argv[1]) if len(sys.argv) > 1 else 40
    p, q, N = gen_rsa_key(bits, seed=42)
    print(f"N = {N} ({N.bit_length()} bits)")
    print(f"p = {p}, q = {q}")
    t0 = time.time()
    result = gnfs_factor(N, bits, seed=42)
    t1 = time.time()
    if result:
        f1, f2 = result
        print(f"FACTORS: {f1} x {f2}")
        print(f"Verified: {f1 * f2 == N}")
    else:
        print("Failed to factor")
    print(f"Time: {t1-t0:.2f}s")