# Post-Quantum Readiness — enigma_bounty (ZERO CORE)

## Exposure
- Algorithms: secp256k1 ECDSA, ECDLP (Pollard rho), GNFS, ECM.
- ECDSA is broken by Shor's algorithm on a quantum computer.
- This repo is an educational/cryptanalysis stack. Includes nonce-reuse key recovery demo.

## Status (2026-12)
- No production keys. Educational use only.

## Action
- Do not use the ECDSA module for production signing.
- Document migration path to ML-DSA/SLH-DSA for any production use.
- Keep stdlib-only constraint.
