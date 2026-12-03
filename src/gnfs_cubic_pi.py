import sys
sys.dont_write_bytecode = True
import random, time, math
sys.path.insert(0, '/tmp/rsa_toy')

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
    m = int(round(N ** (1.0 / degree)))
    while m ** degree > N: m -= 1
    while (m + 1) ** degree <= N: m += 1
    # Ensure leading coeff >= 1
    while True:
        coeffs = []; rem = N
        for i in range(degree + 1):
            coeffs.append(rem % m); rem //= m
        if rem > 0: coeffs.append(rem)
        while len(coeffs) < degree + 1: coeffs.append(0)
        f_high = list(reversed(coeffs[:degree + 1]))
        while len(f_high) > 1 and f_high[0] == 0: f_high.pop(0)
        while len(f_high) < degree + 1: f_high.insert(0, 0)
        if f_high[0] != 0:
            return f_high, m
        m -= 1

def to_low(f_high):
    return list(reversed(f_high))

# --- Cubic field arithmetic (monic, low-to-high: [a0, a1, a2, a3=1]) ---

def cubic_mul(a, b, f, mod=None):
    """Multiply two elements in F[x]/(f) where f is cubic (low-to-high).
    Elements are triples (u, v, w) = u + v*x + w*x^2.
    f = [a0, a1, a2, a3] (a3 should be 1 for monic)."""
    a0, a1, a2, a3 = f
    u1, v1, w1 = a
    u2, v2, w2 = b
    # Product coefficients before reduction
    # x^3 = (-a2*x^2 - a1*x - a0) / a3
    # x^4 = x*x^3 = (a2^2 - a1*a3)*x^2/a3^2 + (a2*a1 - a0*a3)*x/a3^2 + a2*a0/a3^2 ... 
    # Let's compute in terms of a3
    inv_a3 = pow(a3, -1, mod) if mod else 1.0 / a3
    
    # c0 = u1*u2 + (v1*w2 + w1*v2)*(-a0/a3) + w1*w2*(a2*a0/a3^2 - a1*a0/a3^2? no)
    # This is getting messy. Let's do it step by step with integer arithmetic.
    
    # First compute product as polynomial (degree up to 4)
    # coeff[k] for x^k
    c = [0]*5
    # (u1)(u2 + v2*x + w2*x^2) + v1*x*(...) + w1*x^2*(...)
    c[0] += u1*u2
    c[1] += u1*v2 + v1*u2
    c[2] += u1*w2 + v1*v2 + w1*u2
    c[3] += v1*w2 + w1*v2
    c[4] += w1*w2
    
    # Reduce x^4 and x^3
    # x^3 = (-a2*x^2 - a1*x - a0) / a3
    # x^4 = x*x^3 = (-a2*x^3 - a1*x^2 - a0*x) / a3
    #     = (-a2*(-a2*x^2 - a1*x - a0) - a1*x^2 - a0*x) / a3
    #     = (a2^2*x^2 + a2*a1*x + a2*a0 - a1*x^2 - a0*x) / a3
    #     = ((a2^2 - a1)*x^2 + (a2*a1 - a0)*x + a2*a0) / a3
    # But we need to divide by a3 again for x^4 = (above)/a3
    
    # Actually, let's reduce in two steps:
    # Step 1: reduce x^4 -> x^3, x^2, x, const
    # coeff[4]*x^4 = coeff[4]/a3 * ((a2^2 - a1)*x^2 + (a2*a1 - a0)*x + a2*a0) ... wait, this has /a3^2
    
    # This is getting complicated. Let's use a different approach: work mod a3.
    # For monic (a3=1), this simplifies greatly.
    if a3 != 1:
        # Scale to make monic: divide all coeffs by a3
        # f_mon = f / a3, and the ring is the same up to scaling
        # Actually, let's just require monic
        pass
    
    assert a3 == 1, "Only monic cubics supported"
    
    # For monic cubic: x^3 = -a2*x^2 - a1*x - a0
    # x^4 = (a2^2 - a1)*x^2 + (a2*a1 - a0)*x + a2*a0
    for i in range(4, 2, -1):
        if i == 4:
            coeff = c[4]
            c[4] = 0
            c[2] += coeff * (a2*a2 - a1)
            c[1] += coeff * (a2*a1 - a0)
            c[0] += coeff * (a2*a0)
        if i == 3:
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
    """Find prime p where cubic f is irreducible mod p."""
    a0, a1, a2, a3 = f
    p = start
    if p % 2 == 0: p += 1
    while True:
        if not is_prime(p):
            p += 2; continue
        if a3 % p == 0:
            p += 2; continue
        # Check irreducibility: f has no roots mod p
        has_root = False
        for x in range(p):
            val = (a0 + a1*x + a2*x*x + a3*x*x*x) % p
            if val == 0:
                has_root = True; break
        if has_root:
            p += 2; continue
        return p

def find_sqrt_mod_p_cubic(gamma, f, p):
    """Find sqrt of gamma in F_p[x]/(f) where f is irreducible cubic mod p.
    gamma is (u, v, w). Returns (u, v, w) or None."""
    gamma = (gamma[0] % p, gamma[1] % p, gamma[2] % p)
    # Check if gamma is a square: gamma^((p^3-1)/2) == 1
    order = (pow(p, 3) - 1) // 2
    if cubic_pow(gamma, order, f, p) != (1, 0, 0):
        return None
    
    # Tonelli-Shanks in F_{p^3}
    n = pow(p, 3) - 1
    S = 0; Q = n
    while Q % 2 == 0:
        Q //= 2; S += 1
    
    # Find non-residue z
    z = None
    for u in range(p):
        for v in range(p):
            for w in range(p):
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

def prime_ideal_valuation(a, b, p, r_root):
    """Compute v_{(p, r)}(a - b*alpha) = v_p(a - b*r) for prime ideal (p, r).
    
    In the ring of integers O_K, for a prime ideal P = (p, alpha - r) above p,
    the valuation of (a - b*alpha) at P is v_p(a - b*r) (the p-adic valuation
    of a - b*r), provided r is a simple root of f(x) mod p.
    
    This is because (a - b*alpha) mod P = (a - b*r) mod p, and the exponent
    of P in the factorization of (a - b*alpha) equals the p-adic valuation of
    this residue (for unramified primes).
    
    Returns the exponent (integer >= 0).
    """
    val = a - b * r_root
    if val == 0:
        return 0  # Degenerate case: skip (infinite valuation)
    temp = abs(val)
    exp = 0
    while temp % p == 0:
        temp //= p
        exp += 1
    return exp


def factor_prime_ideals(a, b, prime_ideals, pi_index):
    """Factor the algebraic element (a - b*alpha) into prime ideals.
    
    Returns a dict: {(p, r): exponent} for all prime ideals (p, r) that divide
    (a - b*alpha), with exponents mod 2 (for F2 matrix).
    
    For each prime ideal (p, r), the exponent is v_p(a - b*r) mod 2.
    """
    result = {}
    for (p, r_root) in prime_ideals:
        exp = prime_ideal_valuation(a, b, p, r_root)
        if exp % 2 == 1:
            result[(p, r_root)] = 1
    return result


def hensel_lift_sqrt_cubic(gamma, f, p, bound):
    """Lift sqrt(gamma) from mod p to mod p^k where p^k > bound.
    Uses Newton's method for reciprocal sqrt, then multiplies by gamma."""
    a0, a1, a2, a3 = f
    assert a3 == 1
    
    sqrt_p = find_sqrt_mod_p_cubic(gamma, f, p)
    if sqrt_p is None:
        return None
    
    # We need to lift sqrt_p. Use Newton for reciprocal sqrt.
    # beta = 1/sqrt(gamma), Newton: beta = beta*(3 - gamma*beta^2)/2
    # Then sqrt(gamma) = gamma * beta
    
    # But we have sqrt_p = sqrt(gamma) mod p, not 1/sqrt(gamma).
    # We need to invert sqrt_p to get 1/sqrt(gamma) mod p.
    # Inverse of (u, v, w) in F_{p^3}: use extended Euclid or compute via pow.
    # Since F_{p^3} is a field, inverse = elem^(p^3 - 2)
    
    beta = cubic_pow(sqrt_p, pow(p, 3) - 2, f, p)  # 1/sqrt(gamma) mod p
    
    pk = p
    gu, gv, gw = (gamma[0] % pk, gamma[1] % pk, gamma[2] % pk)
    
    while pk < bound:
        pk2 = pk * pk
        beta_mod = (beta[0] % pk2, beta[1] % pk2, beta[2] % pk2)
        gamma_mod = (gamma[0] % pk2, gamma[1] % pk2, gamma[2] % pk2)
        
        # beta^2
        beta_sq = cubic_mul(beta_mod, beta_mod, f, pk2)
        # gamma * beta^2
        gamma_beta_sq = cubic_mul(gamma_mod, beta_sq, f, pk2)
        # 3 - gamma*beta^2
        three_minus = ((3 - gamma_beta_sq[0]) % pk2, (-gamma_beta_sq[1]) % pk2, (-gamma_beta_sq[2]) % pk2)
        # beta * (3 - gamma*beta^2)
        product = cubic_mul(beta_mod, three_minus, f, pk2)
        # / 2
        inv2 = pow(2, -1, pk2)
        new_beta = ((product[0] * inv2) % pk2, (product[1] * inv2) % pk2, (product[2] * inv2) % pk2)
        
        beta = new_beta
        pk = pk2
    
    # sqrt(gamma) = gamma * beta
    gamma_mod = (gamma[0] % pk, gamma[1] % pk, gamma[2] % pk)
    sqrt_result = cubic_mul(gamma_mod, beta, f, pk)
    
    # Convert to signed
    def to_signed(x, mod):
        return x if x <= mod // 2 else x - mod
    u = to_signed(sqrt_result[0], pk)
    v = to_signed(sqrt_result[1], pk)
    w = to_signed(sqrt_result[2], pk)
    
    return u, v, w, pk

def gnfs_cubic(N, bits, B=None, M=None, seed=42):
    random.seed(seed)
    if B is None: B = min(500, max(50, bits * 8))
    if M is None: M = B * 3
    
    f_high, m = poly_select(N, 3)
    f_low = to_low(f_high)  # low-to-high
    # Ensure length 4
    while len(f_low) < 4: f_low.append(0)
    a0, a1, a2, a3 = f_low[:4]
    
    # Make monic if possible
    if a3 != 1 and a3 != 0:
        # Divide by a3
        inv = pow(a3, -1, 1)  # just for rational
        f_low = [c // a3 for c in f_low]  # approximate
        # This won't work for non-divisible. Let's check.
        if any(f_low[i] * a3 != f_low_orig if False else False for i in range(4)):
            pass
    # Actually, let's just use the polynomial as-is and handle non-monic
    f_low = to_low(f_high)
    while len(f_low) < 4: f_low.append(0)
    a0, a1, a2, a3 = f_low[:4]
    
    if a3 == 0:
        # Degree dropped, shouldn't happen
        print("WARNING: leading coeff is 0, degree dropped")
    
    print(f"  Poly: {f_high} (high-to-low), m={m}")
    print(f"  f_low: {f_low}")
    
    factor_base = [p for p in range(2, B+1) if is_prime(p)]
    all_primes = list(factor_base)
    prime_index = {p: i for i, p in enumerate(all_primes)}
    
    # Build prime ideals: for each p, find roots of f mod p
    prime_ideals = []  # list of (p, root)
    pi_index = {}  # (p, root) -> index
    for p in all_primes:
        if a3 % p == 0:
            continue
        for x in range(p):
            val = (a0 + a1*x + a2*x*x + a3*x*x*x) % p
            if val == 0:
                deriv = (a1 + 2*a2*x + 3*a3*x*x) % p
                if deriv != 0:  # simple root
                    pi_index[(p, x)] = len(prime_ideals)
                    prime_ideals.append((p, x))
    
    # Sieve relations (2D)
    M_b = min(M, 200); M_a = min(M, 200)
    relations = []
    for b in range(1, M_b + 1):
        for a in range(-M_a, M_a + 1):
            if a == 0 and b == 0: continue
            rat = a - b * m
            if rat == 0: continue
            # Cubic norm: a^3 + a2*a^2*b + a1*a*b^2 + a0*b^3 (if monic, a3=1)
            # General: (1/a3) * (a3*a^3 + a2*a^2*b + a1*a*b^2 + a0*b^3)
            alg = a3*a*a*a + a2*a*a*b + a1*a*b*b + a0*b*b*b
            if alg == 0: continue
            rat_factors = {}; rat_ok = True; temp = abs(rat)
            for p in all_primes:
                while temp % p == 0:
                    temp //= p; rat_factors[p] = rat_factors.get(p, 0) + 1
            if temp != 1: rat_ok = False
            alg_factors = {}; alg_ok = True; temp = abs(alg)
            # Divide by a3
            temp_alg = abs(alg) // abs(a3) if abs(alg) % abs(a3) == 0 else None
            if temp_alg is None:
                alg_ok = False
            else:
                temp = temp_alg
                for p in all_primes:
                    while temp % p == 0:
                        temp //= p; alg_factors[p] = alg_factors.get(p, 0) + 1
                if temp != 1: alg_ok = False
            if not (rat_ok and alg_ok): continue
            relations.append((a, b, rat, alg, rat_factors, alg_factors))
            if len(relations) >= len(all_primes) * 2 + 50: break
        if len(relations) >= len(all_primes) * 2 + 50: break
    
    print(f"  Relations: {len(relations)}")
    
    # QC primes
    num_qc = 3 * bits
    qc_primes = []
    q = B + 1
    if q % 2 == 0: q += 1
    f_prime_coeffs = [a1, 2*a2, 3*a3]  # derivative of f (low-to-high): a1 + 2*a2*x + 3*a3*x^2
    while len(qc_primes) < num_qc and q < B + 10000:
        if is_prime(q) and q not in prime_index:
            # Find roots of f mod q
            roots = []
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
    
    # Build matrix (reference-style: cross tracking)
    ncols = len(relations)
    nrows = len(all_primes) + len(prime_ideals) + len(qc_primes)
    A = [[0] * ncols for _ in range(nrows)]
    for j, (a, b, rat, alg, rat_factors, alg_factors) in enumerate(relations):
        # Rational primes: track algebraic norm (r[3] in reference) parity
        # For each rational prime p, check if p divides alg (norm) oddly
        temp_alg = abs(alg)
        for p in all_primes:
            tmp = p
            tmp2 = 0
            while temp_alg % tmp == 0:
                tmp *= p
                tmp2 ^= 1
            if tmp2:
                A[prime_index[p]][j] = 1
        
        # Prime ideals: compute v_{(p,r)}(a - b*alpha) = v_p(a - b*r) for each (p, r)
        # This is the correct prime ideal valuation: (a - b*alpha) mod (p, alpha-r) = a - b*r mod p
        for (p, r_root) in prime_ideals:
            # Compute v_p(a - b*r_root)
            val = a - b * r_root
            if val == 0:
                # Divisible by all powers of p (high valuation) - treat as 0 mod 2 (even)
                # In practice this is rare; skip to avoid infinite loop
                continue
            temp = abs(val)
            exp = 0
            while temp % p == 0:
                temp //= p
                exp += 1
            if exp % 2 == 1:
                A[len(all_primes) + pi_index[(p, r_root)]][j] = 1
        
        # QC primes
        for qi, (q, s) in enumerate(qc_primes):
            val = (a * s - b) % q
            if val == 0:
                A[len(all_primes) + len(prime_ideals) + qi][j] = 0
            else:
                A[len(all_primes) + len(prime_ideals) + qi][j] = 1 if pow(val, (q-1)//2, q) == q-1 else 0
    
    # Gaussian elimination
    Mmat = [row[:] for row in A]
    row = 0; pivots = []
    for col in range(ncols):
        if row >= nrows: break
        pivot = None
        for r in range(row, nrows):
            if Mmat[r][col] == 1: pivot = r; break
        if pivot is None: continue
        if pivot != row: Mmat[row], Mmat[pivot] = Mmat[pivot], Mmat[row]
        pivots.append(col)
        for r in range(nrows):
            if r != row and Mmat[r][col] == 1:
                Mmat[r] = [Mmat[r][k] ^ Mmat[row][k] for k in range(ncols)]
        row += 1
    free_cols = [c for c in range(ncols) if c not in pivots]
    ns_list = []
    for free in free_cols:
        vec = [0] * ncols; vec[free] = 1
        for r, col in enumerate(reversed(pivots)):
            pivot_row = len(pivots) - 1 - r
            if Mmat[pivot_row][free] == 1: vec[col] ^= 1
        ns_list.append(vec)
    
    print(f"  Prime ideals: {len(prime_ideals)}")
    print(f"  Nullspace vectors: {len(ns_list)}")
    
    # Hensel
    f_cubic = f_low[:4]
    if len(f_cubic) < 4: f_cubic += [0] * (4 - len(f_cubic))
    p_hensel = find_irreducible_cubic(f_cubic, 100)
    print(f"  Hensel prime: {p_hensel}")
    
    # Try each nullspace vector
    for vi, vec in enumerate(ns_list):
        indices = [i for i, bit in enumerate(vec) if bit == 1]
        if not indices: continue
        
        # Rational side: X = prod (a_i - b_i * m) mod N
        X = 1
        for idx in indices:
            a, b, rat, alg, rf, af = relations[idx]
            X = (X * (rat % N)) % N
        
        # x = sqrt(X) in integers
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
        
        # Algebraic side: gamma = prod (a_i - b_i * alpha) in O_K
        gamma = (1, 0, 0)  # 1
        for idx in indices:
            a, b, rat, alg, rf, af = relations[idx]
            # factor = a - b*alpha = (a, -b, 0) as (u, v, w)
            factor = ((-b) % N, a % N, 0)
            gamma = cubic_mul(gamma, factor, f_cubic)  # exact integer (no mod)
        
        # prod of norms
        prod_alg = 1
        for idx in indices:
            a, b, rat, alg, rf, af = relations[idx]
            prod_alg *= abs(alg)
        
        # Check if prod_alg / a3^len is a perfect square
        a3 = f_cubic[3]
        # gamma's norm should be prod_alg / a3^len(indices)
        # Actually, norm(a - b*alpha) = alg / a3 (for monic-ish)
        # Let's just try to find integer sqrt of prod_alg
        y_alg = math.isqrt(prod_alg)
        if y_alg * y_alg != prod_alg:
            # Try dividing by a3
            if prod_alg % (a3 ** len(indices)) == 0:
                temp = prod_alg // (a3 ** len(indices))
                y_alg = math.isqrt(temp)
                if y_alg * y_alg != temp:
                    continue
            else:
                continue
        
        # Hensel lifting
        gamma_tuple = (gamma[0], gamma[1], gamma[2])
        bound = max(1 << 60, abs(prod_alg))
        result = hensel_lift_sqrt_cubic(gamma_tuple, f_cubic, p_hensel, bound)
        if result is None:
            continue
        
        beta_u, beta_v, beta_w, pk = result
        # Y = beta(m) = beta_u + beta_v*m + beta_w*m^2 mod N
        Y = (beta_u + beta_v * (m % N) + beta_w * (m % N) * (m % N)) % N
        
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
    p, q, N = gen_rsa_key(40, seed=42)
    print(f"N = {N} ({N.bit_length()} bits)")
    print(f"p = {p}, q = {q}")
    t0 = time.time()
    result = gnfs_cubic(N, 40, seed=42)
    t1 = time.time()
    if result:
        f1, f2 = result
        print(f"FACTORS: {f1} x {f2}")
        print(f"Verified: {f1 * f2 == N}")
    else:
        print("Failed to factor")
    print(f"Time: {t1-t0:.2f}s")
