#!/bin/bash
set -euo pipefail

# Enigma solution container entrypoint
# Challenge input is mounted at /challenge_input (file or directory)
# Output is written to stdout in Enigma solution protocol format.

CHALLENGE_PATH="${1:-/challenge_input}"

# If /challenge_input is a directory, look for challenge.json inside
if [ -d "$CHALLENGE_PATH" ]; then
    if [ -f "$CHALLENGE_PATH/challenge.json" ]; then
        CHALLENGE_PATH="$CHALLENGE_PATH/challenge.json"
    elif [ -f "$CHALLENGE_PATH/problem.json" ]; then
        CHALLENGE_PATH="$CHALLENGE_PATH/problem.json"
    fi
fi

# Run the solver with Enigma-compatible output
exec python3 /app/src/enigma_adapter.py solve --challenge "$CHALLENGE_PATH" --format enigma