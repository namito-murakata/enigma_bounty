# ZERO CORE — Enigma Solution Container
# Based on Python 3.12 stdlib only (no external dependencies)
# Reads challenge from /challenge_input, outputs Enigma-compatible solution via stdout.

FROM python:3.12-slim

LABEL maintainer="ZERO / JSSH-2026-0001"
LABEL description="ZERO CORE cryptographic solver for Enigma (SN 63)"

# Copy solver source
COPY src/ /app/src/
COPY entrypoint.sh /app/entrypoint.sh

WORKDIR /app

# Make entrypoint executable
RUN chmod +x /app/entrypoint.sh

# Default: run solver
ENTRYPOINT ["/app/entrypoint.sh"]
CMD ["/challenge_input"]