# ZERO CORE — Cryptographic Verification Stack (JSSH-2026-0001)

> **Zero external dependencies.** Every module runs on Python 3.12 standard library only.
> No `pip install`. No network access required. Fully self-verifying.

ZERO CORE is a cryptographic verification and cryptanalysis stack built on the
JSSH (JSON-native interface, dispatch, structured results) architecture.
It provides:

- **secp256k1 ECDSA** — key generation, deterministic signing (RFC 6979),
  verification, DER encode/decode, public-key serialization, nonce-reuse key
  recovery (educational), BIP-62 low-s, malleability checks, EVM address derivation.
- **secp256k1 ECDLP solver** — Pollard's rho (Floyd + distinguished points),
  works on toy curves and demonstrates infeasibility on full secp256k1 (2^128).
- **Cubic GNFS** — General Number Field Sieve for integer factorization,
  with prime ideal factorization (v_p(a - b*r) valuations), Hensel lifting.
  Scaled version with sparse matrices, prime-based sieve, QC primes.
- **ECM** — Elliptic Curve Method for medium factors (up to ~100 bits).
  Pure Python stdlib, self-verifying.
- **Unified factor module** — auto-selects best method by bit size:
  trial division → Pollard rho → ECM → GNFS.
- **C++/CUDA acceleration design** — sieve kernel, CPU validation (5.3x faster
  than Python), Makefile.
- **Enigma submission adapter** — connects ZERO CORE to Enigma (qBitTensor Labs)
  public challenge problems. Auto-selects solver, self-verifies (p*q==N),
  emits JSSH Proof JSON with timing + SHA-256.
- **Key Smith** — 6 key types (secp256k1, Ed25519, X25519, RSA, symmetric,
  DH), 26 self-tests.

## Quick start

```sh
# Self-tests (all stdlib)
python3 src/secp256k1_ecdsa.py selftest
python3 src/secp256k1_ecdlp.py selftest
python3 src/enigma_adapter.py selftest

# Generate a keypair
python3 src/secp256k1_ecdsa.py keygen

# Sign / verify
python3 src/secp256k1_ecdsa.py sign <privkey_hex> "hello"
python3 src/secp256k1_ecdsa.py verify <pubkey_hex> "hello" <r_hex> <s_hex>

# Nonce-reuse key recovery demo
python3 src/secp256k1_ecdsa.py nonce_reuse_demo

# Factor a demo challenge
python3 src/enigma_adapter.py demo --bits 40

# Solve an Enigma challenge file
python3 src/enigma_adapter.py solve --challenge challenge.json
```

## Repository layout

```
zero_core_repo/
├── README.md
├── LICENSE
├── .gitignore
├── src/
│   ├── secp256k1_ecdsa.py      # secp256k1 ECDSA (stdlib only)
│   ├── secp256k1_ecdlp.py      # ECDLP solver (Pollard's rho)
│   ├── enigma_adapter.py       # Enigma challenge adapter
│   ├── gnfs_cubic_pi.py        # Cubic GNFS with prime ideals
│   ├── gnfs_scaled.py          # Scalable GNFS (sparse matrix, QC primes)
│   ├── ecm_factor.py           # ECM factorization (up to ~100 bits)
│   └── factor.py               # Unified factor module (auto-select)
├── docs/
│   └── GNFS_CUDA_DESIGN.md     # C++/CUDA acceleration design
├── cuda/
│   ├── sieve.cu                # CUDA sieve kernel
│   ├── sieve_cpu.cpp           # CPU validation (compiled+tested)
│   └── Makefile
└── tests/
    └── (selftests invoked via src/* selftest)
```

## Design principles

1. **Zero external dependencies** — Python 3.12 stdlib only. No `pip install`.
2. **Self-verifying** — every result includes `p*q==N` (or `k*G==Q`) check.
3. **Deterministic** — RFC 6979 deterministic nonces; reproducible commands.
4. **Honest scope** — secp256k1 full ECDLP (2^128) is reported as infeasible,
   not papered over. RSA-1024+ factorization requires GNFS and is not solved
   by the included toy-scale solvers.
5. **JSSH Proof JSON** — every submission emits a structured proof with
   execution time, solver name, verification result, and SHA-256.

## Evidence status labels

All claims in this repository are labeled:
- **VERIFIED** — independently reproduced with numeric evidence.
- **OBSERVED** — measured but not independently reproduced.
- **INFERRED** — reasoned from available data.
- **UNKNOWN** — not yet established.

## License

JSSH-2026-0001 (see LICENSE).

## Contributing

Pull requests welcome. Keep it stdlib-only. Add self-tests for new modules.
Run `python3 src/<module>.py selftest` before submitting.
