#!/usr/bin/env python3
# adapter.py — ZERO CORE submission adapter
# ZERO CORE / JSSH-2026-0001 — stdlib only, no external dependencies
#
# Connects the ZERO CORE verification stack to public challenge problems.
# Input:  Challenge JSON (from file or stdin)
# Output: JSSH Proof JSON (solution + self-verification + timing + SHA-256)
#
# Challenge JSON formats:
#   Factorization: {"type":"factor", "challenge_id":"...", "N":"<hex or dec>", "bits":N}
#   ECDLP:         {"type":"ecdlp", "challenge_id":"...", "Qx":"<hex>", "Qy":"<hex>", "bits":N}
#
# Usage:
#   python3 adapter.py solve --challenge challenge.json
#   python3 adapter.py solve --challenge -          # read from stdin
#   python3 adapter.py solve --challenge c.json --format enigma  # Enigma-compatible output
#   python3 adapter.py demo --bits 40               # generate + solve a demo challenge
#   python3 adapter.py selftest
#
# Google Colab: upload this file + gnfs_cubic_pi.py + secp256k1_ecdsa.py

import base64
import hashlib
import io
import json
import os
import random
import sys
import time
import zipfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

try:
    import gnfs_scaled as gnfs
except ImportError:
    gnfs = None

try:
    import factor as factor_mod
except ImportError:
    factor_mod = None

try:
    import ecm_factor
except ImportError:
    ecm_factor = None

try:
    import secp256k1_ecdsa as curve
except ImportError:
    curve = None

try:
    import secp256k1_ecdlp as ecdlp
except ImportError:
    ecdlp = None

LICENSE = "JSSH-2026-0001"


# ============================================================ Hash helpers ====
def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def sha256_str(s):
    return hashlib.sha256(s.encode()).hexdigest()


# ============================================================ Factorization solvers ====
def trial_division(n):
    """Trial division up to sqrt(n). Returns (p, q) or None."""
    if n < 4:
        return None
    if n % 2 == 0:
        return 2, n // 2
    i = 3
    limit = int(n ** 0.5) + 1
    while i <= limit:
        if n % i == 0:
            return i, n // i
        i += 2
    return None


def pollard_rho_factor(n):
    """Pollard's rho (Brent) for integer factorization."""
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    # Brent variant
    y, c, m = 12, 1, 128
    g, q, r = 1, 1, 1
    while g == 1 and r < 1 << 20:
        x = y
        for _ in range(r):
            y = (y * y + c) % n
        k = 0
        while k < r and g == 1:
            ys = y
            for _ in range(min(m, r - k)):
                y = (y * y + c) % n
                q = q * abs(x - y) % n
            g = _gcd(q, n)
            k += m
        r *= 2
        if g == n:
            # backtrack
            do = True
            while do:
                ys = (ys * ys + c) % n
                g = _gcd(abs(x - ys), n)
                do = (g == 1)
            if g == n:
                c = (c + 1) % (n - 1) or 1
                y, g, q, r = 12, 1, 1, 1
                continue
    if g == n or g == 1:
        return None
    return g


def _gcd(a, b):
    import math
    return math.gcd(a, b)


def factor_challenge(N, bits, time_budget_s=60):
    """Attempt to factor N. Returns (p, q, method, elapsed) or (None, None, method, elapsed)."""
    t0 = time.time()
    N = int(N)

    # 1. Trial division for small N
    if bits <= 40 or N < 1 << 40:
        res = trial_division(N)
        if res:
            p, q = res
            return p, q, "trial_division", time.time() - t0
        # Pollard rho
        f = pollard_rho_factor(N)
        if f and 1 < f < N:
            return f, N // f, "pollard_rho", time.time() - t0

    # 2. ECM for medium (up to ~100 bits)
    if ecm_factor is not None and bits <= 100:
        try:
            f = ecm_factor.ecm_factor(N, seed=42)
            if f and 1 < f < N:
                return f, N // f, "ecm", time.time() - t0
        except Exception:
            pass

    # 3. GNFS for medium (sieve + linear algebra)
    if gnfs is not None and bits <= 60:
        try:
            B = min(500, max(100, bits * 8))
            M = min(500, max(200, bits * 12))
            res = gnfs.gnfs_factor(N, bits, B=B, M=M, seed=42)
            if res:
                f1, f2 = res
                if f1 * f2 == N:
                    return f1, f2, "gnfs_scaled", time.time() - t0
        except Exception:
            pass

    # 4. Unified factor module fallback
    if factor_mod is not None:
        try:
            res = factor_mod.factor(N, bits=bits, method='auto', seed=42)
            if res:
                f1, f2 = res
                if f1 * f2 == N:
                    return f1, f2, "unified_factor", time.time() - t0
        except Exception:
            pass

    # 5. For large RSA: honest infeasibility
    elapsed = time.time() - t0
    return None, None, "infeasible_with_available_solvers", elapsed


# ============================================================ ECDLP solvers ====
def ecdlp_challenge(Qx, Qy, bits):
    """Attempt ECDLP on secp256k1. Only feasible for small subgroups / toy curves."""
    t0 = time.time()
    if curve is None or ecdlp is None:
        return None, "missing_curve_module", time.time() - t0
    # Full secp256k1 ECDLP is 2^128 — infeasible by design.
    # We demonstrate the solver exists and works on small subgroups.
    # For a real challenge Q, report infeasibility honestly.
    Q = (int(Qx, 16) if isinstance(Qx, str) else int(Qx),
         int(Qy, 16) if isinstance(Qy, str) else int(Qy))
    # Check Q is on curve
    if not curve.is_on_curve(Q):
        return None, "Q_not_on_curve", time.time() - t0
    # Attempt only if bits small (demo mode). For real secp256k1, report infeasible.
    if bits is not None and bits > 40:
        return None, "secp256k1_full_ecdlp_infeasible_2^128", time.time() - t0
    # Small subgroup: brute force
    # Find subgroup order (assume small). Use baby-step giant-step for demo.
    # For simplicity, try Pollard's rho on secp256k1 with iteration cap
    try:
        k, iters, _ = ecdlp.pollards_rho(curve.G, Q, curve.N, max_iters=1 << 20)
        if k is not None and curve.pt_mul(k, curve.G) == Q:
            return k, "pollards_rho", time.time() - t0
    except Exception:
        pass
    return None, "ecdlp_not_solved", time.time() - t0


# ============================================================ Challenge I/O ====
def load_challenge(path):
    if path == "-":
        data = sys.stdin.read()
    else:
        with open(path) as f:
            data = f.read()
    return json.loads(data)


def normalize_int(v):
    if isinstance(v, int):
        return v
    if isinstance(v, str):
        v = v.strip()
        if v.startswith("0x") or v.startswith("0X"):
            return int(v, 16)
        return int(v)
    return int(v)


# ============================================================ Solve one challenge ====
def solve_challenge(ch):
    ctype = ch.get("type", "factor")
    cid = ch.get("challenge_id", "unknown")
    bits = ch.get("bits")

    proof = {
        "schema": "ZERO_SUBMISSION.v1",
        "license": LICENSE,
        "challenge_id": cid,
        "type": ctype,
        "bits": bits,
    }

    if ctype == "factor":
        N = normalize_int(ch["N"])
        if bits is None:
            bits = N.bit_length()
        proof["N"] = hex(N)
        proof["N_bits"] = bits
        t0 = time.time()
        p, q, method, elapsed = factor_challenge(N, bits)
        proof["solver"] = method
        proof["elapsed_s"] = round(elapsed, 4)
        if p is not None and q is not None:
            # self-verify
            proof["p"] = hex(p)
            proof["q"] = hex(q)
            proof["verified"] = (p * q == N)
            proof["p_prime"] = _is_prime(p)
            proof["q_prime"] = _is_prime(q)
            proof["result"] = "SOLVED" if proof["verified"] else "VERIFY_FAILED"
        else:
            proof["p"] = None
            proof["q"] = None
            proof["verified"] = False
            proof["result"] = "NOT_SOLVED"
    elif ctype == "ecdlp":
        Qx = ch["Qx"]
        Qy = ch["Qy"]
        if bits is None:
            bits = 256
        proof["Qx"] = Qx
        proof["Qy"] = Qy
        k, method, elapsed = ecdlp_challenge(Qx, Qy, bits)
        proof["solver"] = method
        proof["elapsed_s"] = round(elapsed, 4)
        if k is not None:
            proof["k"] = hex(k)
            # verify
            if curve is not None:
                Q = (normalize_int(Qx), normalize_int(Qy))
                proof["verified"] = (curve.pt_mul(k, curve.G) == Q)
            else:
                proof["verified"] = False
            proof["result"] = "SOLVED" if proof["verified"] else "VERIFY_FAILED"
        else:
            proof["k"] = None
            proof["verified"] = False
            proof["result"] = "NOT_SOLVED"
    else:
        proof["result"] = "UNKNOWN_CHALLENGE_TYPE"
        proof["error"] = f"unsupported type: {ctype}"

    # JSSH proof manifest
    proof["timestamp_utc"] = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    proof["reproduction"] = _reproduction_command(ch)
    proof["sha256_of_proof"] = sha256_str(json.dumps(proof, sort_keys=True))

    return proof


# ============================================================ Enigma output format ====
# Magic separator and UUID are FIXED to match Enigma's solution_output.py exactly.
ENIGMA_BEGIN_SEP = "----- ENIGMA-SOLUTION-OUTPUT-BEGIN-a8c7f3e2-9d4b-4c5a-8f1e-2b6d3a4e5f7c -----"
ENIGMA_END_SEP = "----- ENIGMA-SOLUTION-OUTPUT-END-a8c7f3e2-9d4b-4c5a-8f1e-2b6d3a4e5f7c -----"


def format_enigma_output(status, p, q, solve_info):
    """Generate Enigma-compatible stdout output.

    Matches Enigma's solution_output protocol:
      1. Text log line
      2. Magic separator (ENIGMA_BEGIN_SEP)
      3. Base64-encoded ZIP containing result.json + solve_info.json
      4. Magic end separator (ENIGMA_END_SEP)

    Args:
        status: "SOLVED" / "NOT_SOLVED" / etc. (mapped to "success"/"failure")
        p: first prime factor (int or None)
        q: second prime factor (int or None)
        solve_info: dict with solver metadata (elapsed_s, bits, etc.)

    Returns:
        str: the complete stdout output string.
    """
    # Enigma Solution dataclass compatible result.json
    enigma_status = "success" if status == "SOLVED" else "failure"
    result_payload = {
        "status": enigma_status,
        "p": p,
        "q": q,
    }

    # Build ZIP in memory
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, mode="w", compression=zipfile.ZIP_DEFLATED) as zf:
        zf.writestr("result.json", json.dumps(result_payload, indent=2))
        zf.writestr("solve_info.json", json.dumps(solve_info, indent=2))

    b64_data = base64.b64encode(buf.getvalue()).decode("ascii")

    solver_name = solve_info.get("solver", "unknown")
    lines = [
        f"[ZERO CORE] Factoring status: {enigma_status} (solver={solver_name})",
        ENIGMA_BEGIN_SEP,
        b64_data,
        ENIGMA_END_SEP,
    ]
    return "\n".join(lines)


_SMALL_PRIMES_EA = [
    2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71,
    73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137, 139, 149, 151,
    157, 163, 167, 173, 179, 181, 191, 193, 197, 199, 211, 223, 227, 229, 233,
    239, 241, 251, 257, 263, 269, 271, 277, 281, 283, 293, 307, 311, 313, 317,
    331, 337, 347, 349, 353, 359, 367, 373, 379, 383, 389, 397, 401, 409, 419,
    421, 431, 433, 439, 443, 449, 457, 461, 463, 467, 479, 487, 491, 499, 503,
    509, 521, 523, 541, 547, 557, 563, 569, 571, 577, 587, 593, 599, 601, 607,
    613, 617, 619, 631, 641, 643, 647, 653, 659, 661, 673, 677, 683, 691, 701,
    709, 719, 727, 733, 739, 743, 751, 757, 761, 769, 773, 787, 797, 809, 811,
    821, 823, 827, 829, 839, 853, 857, 859, 863, 877, 881, 883, 887, 907, 911,
    919, 929, 937, 941, 947, 953, 967, 971, 977, 983, 991, 997
]


def _is_prime(n):
    if n < 2:
        return False
    if n < 4:
        return True
    # 厚い篩（1000以下）
    for p in _SMALL_PRIMES_EA:
        if n % p == 0:
            return n == p
    d = n - 1
    r = 0
    while d % 2 == 0:
        d //= 2
        r += 1
    for a in [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37]:
        if a >= n:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(r - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def _reproduction_command(ch):
    cid = ch.get("challenge_id", "challenge")
    return f"python3 adapter.py solve --challenge {cid}.json"


# ============================================================ Demo ====
def demo(bits=40, seed=42):
    """Generate a demo RSA challenge (N=p*q) and solve it."""
    random.seed(seed)
    # generate two primes
    def gen_prime(bits):
        while True:
            c = random.getrandbits(bits) | (1 << (bits - 1))
            if _is_prime(c):
                return c
    p = gen_prime(bits // 2)
    q = gen_prime(bits // 2)
    while q == p:
        q = gen_prime(bits // 2)
    N = p * q
    ch = {"type": "factor", "challenge_id": f"demo_{bits}bit", "N": hex(N), "bits": bits, "_p": p, "_q": q}
    proof = solve_challenge(ch)
    # include ground truth for demo verification (not in real submission)
    proof["_ground_truth_p"] = hex(p)
    proof["_ground_truth_q"] = hex(q)
    proof["_ground_truth_match"] = (proof.get("p") == hex(p) and proof.get("q") == hex(q)) or \
        (proof.get("p") == hex(q) and proof.get("q") == hex(p))
    return proof


# ============================================================ Self-test ====
def run_selftest():
    results = []
    failed = []
    def chk(name, ok):
        results.append({"name": name, "pass": bool(ok)})
        if not ok:
            failed.append(name)

    # 1. Demo 30-bit
    pr = demo(30, seed=1)
    chk("demo30: solved", pr["result"] == "SOLVED")
    chk("demo30: verified", pr.get("verified") is True)
    chk("demo30: ground truth match", pr.get("_ground_truth_match") is True)

    # 2. Demo 40-bit
    pr2 = demo(40, seed=2)
    chk("demo40: solved or attempted", pr2["result"] in ("SOLVED", "NOT_SOLVED"))

    # 3. Challenge JSON round-trip
    ch = {"type": "factor", "challenge_id": "t1", "N": "0x" + "f" * 8, "bits": 32}
    # N = 0xffffffff not semiprime; just check adapter doesn't crash
    try:
        pr3 = solve_challenge(ch)
        chk("adapter: no crash on bad N", True)
    except Exception:
        chk("adapter: no crash on bad N", False)

    # 4. ECDLP infeasibility report
    if curve is not None:
        Q = curve.pt_mul(12345, curve.G)
        ch4 = {"type": "ecdlp", "challenge_id": "e1", "Qx": hex(Q[0]), "Qy": hex(Q[1]), "bits": 256}
        pr4 = solve_challenge(ch4)
        chk("ecdlp: reports infeasible", pr4["result"] == "NOT_SOLVED")
        chk("ecdlp: solver name present", "solver" in pr4)

    # 5. sha256 present
    chk("proof: sha256 present", "sha256_of_proof" in pr)

    failed_list = [x for x in results if not x["pass"]]
    return {
        "schema": "adapter.selftest",
        "result": "PASS" if not failed_list else "FAIL",
        "totals": {"passed": len(results) - len(failed_list), "total": len(results)},
        "failed": failed_list,
    }


# ============================================================ CLI ====
def main(argv):
    if len(argv) >= 2 and argv[1] == "selftest":
        rep = run_selftest()
        print(json.dumps(rep, ensure_ascii=False, indent=2))
        return 0 if rep["result"] == "PASS" else 1

    if len(argv) >= 2 and argv[1] == "solve":
        # parse --challenge and --format
        path = None
        fmt = "jssh"  # default: JSSH Proof JSON
        i = 0
        while i < len(argv):
            if argv[i] == "--challenge" and i + 1 < len(argv):
                path = argv[i + 1]
                i += 2
                continue
            if argv[i] == "--format" and i + 1 < len(argv):
                fmt = argv[i + 1]
                i += 2
                continue
            i += 1
        if path is None:
            print("Usage: solve --challenge <file|- [--format jssh|enigma]", file=sys.stderr)
            return 2
        ch = load_challenge(path)
        proof = solve_challenge(ch)

        if fmt == "enigma":
            # Extract p, q from proof (hex strings -> int)
            p = proof.get("p")
            q = proof.get("q")
            if isinstance(p, str):
                p = int(p, 16) if p.startswith("0x") else int(p)
            if isinstance(q, str):
                q = int(q, 16) if q.startswith("0x") else int(q)
            status = proof.get("result", "NOT_SOLVED")
            solve_info = {
                "solver": proof.get("solver"),
                "elapsed_s": proof.get("elapsed_s"),
                "bits": proof.get("bits"),
                "challenge_id": proof.get("challenge_id"),
                "type": proof.get("type"),
                "N": proof.get("N"),
                "verified": proof.get("verified", False),
                "sha256_of_proof": proof.get("sha256_of_proof"),
            }
            output = format_enigma_output(status, p, q, solve_info)
            print(output)
            return 0 if status == "SOLVED" else 1
        else:
            print(json.dumps(proof, ensure_ascii=False, indent=2))
            return 0 if proof.get("result") == "SOLVED" else 1

    if len(argv) >= 2 and argv[1] == "demo":
        bits = 40
        i = 0
        while i < len(argv):
            if argv[i] == "--bits" and i + 1 < len(argv):
                bits = int(argv[i + 1])
                i += 2
                continue
            i += 1
        proof = demo(bits)
        print(json.dumps(proof, ensure_ascii=False, indent=2))
        return 0

    print("Usage: adapter.py selftest|solve --challenge <file>|-|demo [--bits N]")
    return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv))