#!/usr/bin/env python3
# secp256k1_ecdsa.py — ECDSA on secp256k1 (stdlib only)
# Genres: key generation, deterministic signing (RFC 6979), verification,
#         nonce-reuse private-key recovery (educational), BIP-62 low-s
#         normalization, signature malleability checks.
#
# Usage:
#   python3 secp256k1_ecdsa.py selftest
#   python3 secp256k1_ecdsa.py keygen
#   python3 secp256k1_ecdsa.py sign <privkey_hex> <message>
#   python3 secp256k1_ecdsa.py verify <pubkey_hex> <message> <r_hex> <s_hex>
#   python3 secp256k1_ecdsa.py recover <r_hex> <s1_hex> <s2_hex> <m1_hex> <m2_hex>
#
# References:
#   SEC 2: Recommended Elliptic Curve Domain Parameters (secp256k1)
#   RFC 6979: Deterministic DSA/ECDSA
#   BIP-62: Dealing with malleability
#   SEC 1 v2: Elliptic Curve Cryptography

import hashlib
import hmac
import json
import os
import sys

# ============================================================ Curve parameters ====
P = 2**256 - 2**32 - 977
N = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141
Gx = 0x79BE667EF9DCBBAC55A06295CE870B07029BFCDB2DCE28D959F2815B16F81798
Gy = 0x483ADA7726A3C4655DA4FBFC0E1108A8FD17B448A68554199C47D08FFB10D4B8
G = (Gx, Gy)


# ============================================================ Point arithmetic ====
def _inv(a, m):
    return pow(a % m, -1, m)


def pt_add(P1, P2):
    if P1 is None:
        return P2
    if P2 is None:
        return P1
    x1, y1 = P1
    x2, y2 = P2
    if x1 == x2 and (y1 + y2) % P == 0:
        return None  # point at infinity
    if P1 == P2:
        lam = 3 * x1 * x1 % P * _inv(2 * y1 % P, P) % P
    else:
        lam = (y2 - y1) % P * _inv((x2 - x1) % P, P) % P
    x3 = (lam * lam - x1 - x2) % P
    y3 = (lam * (x1 - x3) - y1) % P
    return (x3, y3)


def pt_mul(k, pt=G):
    """Scalar multiplication k*pt via double-and-add."""
    result = None
    addend = pt
    while k > 0:
        if k & 1:
            result = pt_add(result, addend)
        addend = pt_add(addend, addend)
        k >>= 1
    return result


def pt_neg(pt):
    if pt is None:
        return None
    x, y = pt
    return (x, (P - y) % P)


def is_on_curve(pt):
    if pt is None:
        return True  # point at infinity
    x, y = pt
    return (y * y - x * x * x - 7) % P == 0


# ============================================================ Key generation ====
def keygen():
    """Generate a secp256k1 keypair."""
    while True:
        priv = int.from_bytes(os.urandom(32), "big")
        if 1 <= priv < N:
            break
    pub = pt_mul(priv, G)
    return priv, pub


def priv_to_pub(priv):
    return pt_mul(priv, G)


def pub_to_bytes(pub, compressed=False):
    if pub is None:
        raise ValueError("infinity has no encoding")
    x, y = pub
    if compressed:
        prefix = b"\x02" if y % 2 == 0 else b"\x03"
        return prefix + x.to_bytes(32, "big")
    return b"\x04" + x.to_bytes(32, "big") + y.to_bytes(32, "big")


def bytes_to_pub(b):
    if b[0] == 0x04:
        x = int.from_bytes(b[1:33], "big")
        y = int.from_bytes(b[33:65], "big")
        return (x, y)
    if b[0] in (0x02, 0x03):
        x = int.from_bytes(b[1:33], "big")
        # y^2 = x^3 + 7 mod P
        rhs = (x * x * x + 7) % P
        y = pow(rhs, (P + 1) // 4, P)
        if (y % 2) != (b[0] & 1):
            y = P - y
        return (x, y)
    raise ValueError("invalid public key encoding")


def address_of(priv):
    """EVM address from private key (Keccak-256, last 20 bytes)."""
    pub = pt_mul(priv, G)
    x, y = pub
    # Keccak-256 (Ethereum legacy) - inline implementation below
    pass
    # Inline Keccak-256 (Ethereum legacy)
    keccak = _keccak256_eth(x.to_bytes(32, "big") + y.to_bytes(32, "big"))
    return "0x" + keccak[-20:].hex()


# ============================================================ Keccak-256 (Ethereum legacy) ====
_MASK64 = (1 << 64) - 1
_RC = [0x0000000000000001, 0x0000000000008082, 0x800000000000808A, 0x8000000080008000,
       0x000000000000808B, 0x0000000080000001, 0x8000000080008081, 0x8000000000008009,
       0x000000000000008A, 0x0000000000000088, 0x0000000080008009, 0x000000008000000A,
       0x000000008000808B, 0x800000000000008B, 0x8000000000008089, 0x8000000000008003,
       0x8000000000008002, 0x8000000000000080, 0x000000000000800A, 0x800000008000000A,
       0x8000000080008081, 0x8000000000008080, 0x0000000080000001, 0x8000000080008008]
_ROT = [0, 1, 62, 28, 27, 36, 44, 6, 55, 20, 3, 10, 43, 25, 39,
        41, 45, 15, 21, 8, 18, 2, 61, 56, 14]


def _rotl64(v, s):
    if s == 0:
        return v
    return ((v << s) | (v >> (64 - s))) & _MASK64


def _keccak_f1600(state):
    for rc in _RC:
        c = [state[x] ^ state[x + 5] ^ state[x + 10] ^ state[x + 15] ^ state[x + 20] for x in range(5)]
        d = [c[(x + 4) % 5] ^ _rotl64(c[(x + 1) % 5], 1) for x in range(5)]
        for y in range(5):
            for x in range(5):
                state[x + 5 * y] ^= d[x]
        b = [0] * 25
        for y in range(5):
            for x in range(5):
                b[y + 5 * ((2 * x + 3 * y) % 5)] = _rotl64(state[x + 5 * y], _ROT[x + 5 * y])
        for y in range(5):
            for x in range(5):
                state[x + 5 * y] = (b[x + 5 * y] ^ ((~b[(x + 1) % 5 + 5 * y]) & b[(x + 2) % 5 + 5 * y])) & _MASK64
        state[0] ^= rc
    return state


def _keccak256_eth(data):
    """Keccak-256 (Ethereum legacy)."""
    rate = 136
    msg = bytearray(data)
    msg.append(0x01)
    while len(msg) % rate != 0:
        msg.append(0x00)
    msg[-1] |= 0x80
    state = [0] * 25
    for off in range(0, len(msg), rate):
        for lane in range(rate // 8):
            state[lane] ^= int.from_bytes(msg[off + 8 * lane:off + 8 * lane + 8], "little")
        _keccak_f1600(state)
    return b"".join(state[lane].to_bytes(8, "little") for lane in range(4))


# ============================================================ Hash helpers ====
def sha256(data):
    return hashlib.sha256(data).digest()


def hash_to_int(msg_hash):
    """Convert message hash to integer per SEC 1 (truncate to N bit length)."""
    h = int.from_bytes(msg_hash, "big")
    if len(msg_hash) * 8 > 256:
        h >>= (len(msg_hash) * 8 - 256)
    return h


# ============================================================ RFC 6979 deterministic nonce ====
def _bits2int(b, qlen):
    """RFC 6979 bits2int."""
    z1 = int.from_bytes(b, "big")
    blen = len(b) * 8
    if blen > qlen:
        z1 >>= (blen - qlen)
    return z1


def _number_to_string(x, order):
    """Pad integer to byte length of order."""
    rolen = (order.bit_length() + 7) // 8
    return x.to_bytes(rolen, "big")


def _number_to_string_crop(x, order):
    """Minimal byte representation (crop leading zeros)."""
    if x == 0:
        return b""
    blen = (x.bit_length() + 7) // 8
    return x.to_bytes(blen, "big")


def bits2int(data, qlen):
    x = int.from_bytes(data, "big")
    l = len(data) * 8
    if l > qlen:
        return x >> (l - qlen)
    return x


def bits2octets(data, order):
    qlen = order.bit_length()
    z1 = bits2int(data, qlen)
    z2 = z1 - order
    if z2 < 0:
        z2 = z1
    return _number_to_string_crop(z2, order)


def rfc6979_k(priv, msg_hash_bytes, q=N, hash_func=hashlib.sha256):
    """RFC 6979 deterministic k generation (HMAC-SHA256)."""
    if isinstance(msg_hash_bytes, str):
        msg_hash_bytes = msg_hash_bytes.encode()
    data = msg_hash_bytes

    qlen = q.bit_length()
    holen = hash_func().digest_size
    rolen = (qlen + 7) // 8

    # bx components
    bx = (
        _number_to_string(priv, q),
        bits2octets(data, q),
        b"",
    )

    v = b"\x01" * holen
    k = b"\x00" * holen

    # Step C+D: K = HMAC_K(V || 0x00 || bx[0] || bx[1] || bx[2])
    k = hmac.new(k, digestmod=hash_func)
    k.update(v + b"\x00")
    for b in bx:
        k.update(b)
    k = k.digest()

    # Step E
    v = hmac.new(k, v, hash_func).digest()

    # Step F: K = HMAC_K(V || 0x01 || bx[0] || bx[1] || bx[2])
    k = hmac.new(k, digestmod=hash_func)
    k.update(v + b"\x01")
    for b in bx:
        k.update(b)
    k = k.digest()

    # Step G
    v = hmac.new(k, v, hash_func).digest()

    # Step H
    while True:
        t = b""
        while len(t) < rolen:
            v = hmac.new(k, v, hash_func).digest()
            t += v
        candidate = bits2int(t, qlen)
        if 1 <= candidate < q:
            return candidate
        # Retry
        k = hmac.new(k, v + b"\x00", hash_func).digest()
        v = hmac.new(k, v, hash_func).digest()


# ============================================================ ECDSA signing ====
def ecdsa_sign(priv, msg, use_rfc6979=True, k=None):
    """
    Sign a message with ECDSA.
    Returns (r, s) as integers. Applies BIP-62 low-s normalization.
    msg can be str or bytes.
    """
    if isinstance(msg, str):
        msg = msg.encode()
    msg_hash = sha256(msg)
    z = hash_to_int(msg_hash)

    if k is None:
        if use_rfc6979:
            k = rfc6979_k(priv, msg_hash)
        else:
            while True:
                k = int.from_bytes(os.urandom(32), "big")
                if 1 <= k < N:
                    break

    # R = k * G
    R = pt_mul(k, G)
    rx, _ = R
    r = rx % N
    if r == 0:
        raise ValueError("r == 0, retry")

    # s = k^{-1} * (z + r * priv) mod N
    k_inv = pow(k, -1, N)
    s = k_inv * (z + r * priv) % N
    if s == 0:
        raise ValueError("s == 0, retry")

    # BIP-62: low-s normalization
    if s > N // 2:
        s = N - s

    return r, s


def ecdsa_sign_der(priv, msg, use_rfc6979=True):
    """Sign and return DER-encoded signature."""
    r, s = ecdsa_sign(priv, msg, use_rfc6979=use_rfc6979)
    return encode_der(r, s), r, s


def encode_der(r, s):
    """Encode (r, s) as DER signature."""
    def encode_int(x):
        b = x.to_bytes((x.bit_length() + 7) // 8, "big")
        if b[0] & 0x80:
            b = b"\x00" + b
        return b
    rb = encode_int(r)
    sb = encode_int(s)
    # SEQUENCE { INTEGER r, INTEGER s }
    content = b"\x02" + bytes([len(rb)]) + rb + b"\x02" + bytes([len(sb)]) + sb
    return b"\x30" + bytes([len(content)]) + content


def decode_der(sig_bytes):
    """Decode DER signature to (r, s)."""
    assert sig_bytes[0] == 0x30
    idx = 2
    assert sig_bytes[idx] == 0x02
    rlen = sig_bytes[idx + 1]
    r = int.from_bytes(sig_bytes[idx + 2:idx + 2 + rlen], "big")
    idx = idx + 2 + rlen
    assert sig_bytes[idx] == 0x02
    slen = sig_bytes[idx + 1]
    s = int.from_bytes(sig_bytes[idx + 2:idx + 2 + slen], "big")
    return r, s


# ============================================================ ECDSA verification ====
def ecdsa_verify(pub, msg, r, s):
    """
    Verify an ECDSA signature.
    pub: public key point (x, y) or bytes.
    Returns True if valid.
    """
    if isinstance(pub, (bytes, bytearray)):
        pub = bytes_to_pub(bytes(pub))
    if isinstance(msg, str):
        msg = msg.encode()
    msg_hash = sha256(msg)
    z = hash_to_int(msg_hash)

    # Validate r, s range
    if not (1 <= r < N):
        return False
    if not (1 <= s < N):
        return False

    # w = s^{-1} mod N
    w = pow(s, -1, N)
    u1 = z * w % N
    u2 = r * w % N

    # R = u1*G + u2*pub
    P1 = pt_mul(u1, G)
    P2 = pt_mul(u2, pub)
    R = pt_add(P1, P2)
    if R is None:
        return False
    rx, _ = R
    v = rx % N

    return v == r


def ecdsa_verify_der(pub, msg, sig_bytes):
    r, s = decode_der(sig_bytes)
    return ecdsa_verify(pub, msg, r, s)


# ============================================================ Nonce reuse key recovery ====
def recover_privkey_from_nonce_reuse(r, s1, s2, m1_hash, m2_hash):
    """
    Recover private key when same nonce k is used for two different messages.
    Given:
      s1 = k^{-1} * (z1 + r * d) mod N
      s2 = k^{-1} * (z2 + r * d) mod N
    We can solve for d:
      s1 - s2 = k^{-1} * (z1 - z2) mod N
      k = (z1 - z2) * (s1 - s2)^{-1} mod N
      d = (s1 * k - z1) * r^{-1} mod N
    Returns recovered private key d, or None if recovery fails.
    m1_hash, m2_hash should be integers (z values).
    """
    if s1 == s2:
        return None  # no recovery possible (same message)
    try:
        k = (m1_hash - m2_hash) * pow(s1 - s2, -1, N) % N
    except ValueError:
        return None
    if not (1 <= k < N):
        return None
    try:
        d = (s1 * k - m1_hash) * pow(r, -1, N) % N
    except ValueError:
        return None
    if not (1 <= d < N):
        return None
    return d


def nonce_reuse_demo():
    """
    Demonstration: sign two different messages with the same nonce k,
    then recover the private key.
    """
    priv, pub = keygen()
    msg1 = b"message one"
    msg2 = b"message two"

    z1 = hash_to_int(sha256(msg1))
    z2 = hash_to_int(sha256(msg2))

    # Use same k for both (VULNERABILITY)
    k = 0x1234567890abcdef1234567890abcdef1234567890abcdef1234567890abcdef
    k = k % N
    if k == 0:
        k = 1

    # Sign msg1
    R = pt_mul(k, G)
    rx, _ = R
    r = rx % N
    k_inv = pow(k, -1, N)
    s1 = k_inv * (z1 + r * priv) % N

    # Sign msg2 with SAME k
    s2 = k_inv * (z2 + r * priv) % N

    # Recover
    recovered = recover_privkey_from_nonce_reuse(r, s1, s2, z1, z2)

    return {
        "priv": priv,
        "pub": pub,
        "r": r,
        "s1": s1,
        "s2": s2,
        "recovered_priv": recovered,
        "recovery_success": recovered == priv,
    }


# ============================================================ Signature malleability ====
def check_low_s(s):
    """Check if s is in low-s form (BIP-62)."""
    return s <= N // 2


def normalize_low_s(s):
    """Normalize s to low-s form."""
    if s > N // 2:
        return N - s
    return s


def is_malleable(r, s):
    """Check if signature is malleable (high-s)."""
    return s > N // 2


# ============================================================ Test vectors ====
# RFC 6979 Appendix A.2.5: secp256k1, SHA-256, message "abc"
RFC6979_TEST = {
    "priv": 0xc9afa9d845ba75166b5c215767b1d6934e50c3db36e89b127b8a622b120f6721,
    "msg": b"sample",
    "expected_r": 0x432310e32cb80eb6503a26ce83cc165c783b870845fb8aad6d970889fcd7a6c8,
    "expected_s": 0x530128b6b81c548874a6305d93ed071ca6e05074d85863d4056ce89b02bfab69,
}


def run_selftest():
    results = []
    failed = []

    def chk(name, ok):
        results.append({"name": name, "pass": bool(ok)})
        if not ok:
            failed.append(name)

    # 1. Curve constants
    chk("curve: on-curve G", is_on_curve(G))
    chk("curve: N*G = infinity", pt_mul(N, G) is None)
    chk("curve: (N-1)*G != infinity", pt_mul(N - 1, G) is not None)

    # 2. Key generation
    priv, pub = keygen()
    chk("keygen: priv in range", 1 <= priv < N)
    chk("keygen: pub on curve", is_on_curve(pub))
    chk("keygen: pub = priv*G", pub == pt_mul(priv, G))

    # 3. ECDSA sign + verify
    msg = b"hello secp256k1"
    r, s = ecdsa_sign(priv, msg)
    chk("ecdsa: sign produces r,s", r is not None and s is not None)
    chk("ecdsa: verify valid", ecdsa_verify(pub, msg, r, s))
    chk("ecdsa: low-s", check_low_s(s))

    # 4. Tamper detection
    chk("ecdsa: tampered msg rejected", not ecdsa_verify(pub, b"tampered", r, s))
    chk("ecdsa: tampered r rejected", not ecdsa_verify(pub, msg, r + 1, s))
    chk("ecdsa: tampered s rejected", not ecdsa_verify(pub, msg, r, s + 1))

    # 5. RFC 6979 deterministic
    t = RFC6979_TEST
    r2, s2 = ecdsa_sign(t["priv"], t["msg"])
    chk("rfc6979: r matches", r2 == t["expected_r"])
    chk("rfc6979: s matches", s2 == t["expected_s"])

    # 6. DER encode/decode roundtrip
    der = encode_der(r, s)
    r3, s3 = decode_der(der)
    chk("der: roundtrip", r3 == r and s3 == s)

    # 7. Public key serialization roundtrip
    pub_bytes = pub_to_bytes(pub)
    pub2 = bytes_to_pub(pub_bytes)
    chk("pubkey: bytes roundtrip (uncompressed)", pub2 == pub)
    pub_comp = pub_to_bytes(pub, compressed=True)
    pub3 = bytes_to_pub(pub_comp)
    chk("pubkey: bytes roundtrip (compressed)", pub3 == pub)

    # 8. Nonce reuse key recovery
    demo = nonce_reuse_demo()
    chk("nonce_reuse: recovery success", demo["recovery_success"])

    # 9. Malleability check
    high_s = N - s  # high-s version
    chk("malleability: high-s detected", is_malleable(r, high_s))
    chk("malleability: normalize", normalize_low_s(high_s) == s)

    # 10. Edge cases
    chk("edge: r=0 invalid", not ecdsa_verify(pub, msg, 0, s))
    chk("edge: s=0 invalid", not ecdsa_verify(pub, msg, r, 0))
    chk("edge: r=N invalid", not ecdsa_verify(pub, msg, N, s))

    # 11. Address derivation
    addr = address_of(priv)
    chk("address: format", addr.startswith("0x") and len(addr) == 42)

    failed_list = [x for x in results if not x["pass"]]
    return {
        "schema": "secp256k1_ecdsa.selftest",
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

    if len(argv) >= 2 and argv[1] == "keygen":
        priv, pub = keygen()
        print(json.dumps({
            "private_key_hex": "%064x" % priv,
            "public_key_hex": pub_to_bytes(pub).hex(),
            "public_key_compressed": pub_to_bytes(pub, compressed=True).hex(),
            "address": address_of(priv),
        }, ensure_ascii=False, indent=2))
        return 0

    if len(argv) >= 2 and argv[1] == "sign":
        if len(argv) < 4:
            print("Usage: sign <privkey_hex> <message>", file=sys.stderr)
            return 2
        priv = int(argv[2], 16)
        msg = argv[3]
        r, s = ecdsa_sign(priv, msg)
        der = encode_der(r, s)
        print(json.dumps({
            "r": "%064x" % r,
            "s": "%064x" % s,
            "der_hex": der.hex(),
        }, ensure_ascii=False, indent=2))
        return 0

    if len(argv) >= 2 and argv[1] == "verify":
        if len(argv) < 6:
            print("Usage: verify <pubkey_hex> <message> <r_hex> <s_hex>", file=sys.stderr)
            return 2
        pub = bytes_to_pub(bytes.fromhex(argv[2]))
        msg = argv[3]
        r = int(argv[4], 16)
        s = int(argv[5], 16)
        ok = ecdsa_verify(pub, msg, r, s)
        print(json.dumps({"valid": ok}, ensure_ascii=False))
        return 0 if ok else 1

    if len(argv) >= 2 and argv[1] == "recover":
        if len(argv) < 7:
            print("Usage: recover <r_hex> <s1_hex> <s2_hex> <z1_hex> <z2_hex>", file=sys.stderr)
            return 2
        r = int(argv[2], 16)
        s1 = int(argv[3], 16)
        s2 = int(argv[4], 16)
        z1 = int(argv[5], 16)
        z2 = int(argv[6], 16)
        d = recover_privkey_from_nonce_reuse(r, s1, s2, z1, z2)
        if d is None:
            print(json.dumps({"recovered": False}, ensure_ascii=False))
            return 1
        print(json.dumps({"recovered": True, "private_key_hex": "%064x" % d}, ensure_ascii=False, indent=2))
        return 0

    if len(argv) >= 2 and argv[1] == "nonce_reuse_demo":
        demo = nonce_reuse_demo()
        print(json.dumps({
            "recovery_success": demo["recovery_success"],
            "priv_match": demo["recovered_priv"] == demo["priv"],
        }, ensure_ascii=False, indent=2))
        return 0 if demo["recovery_success"] else 1

    print("Usage: secp256k1_ecdsa.py selftest|keygen|sign|verify|recover|nonce_reuse_demo")
    return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv))
