#!/usr/bin/env bash
set -euo pipefail

# Runs all standalone exact-rational verifiers for Paper A.
# Requires Python 3.10 or newer with assertions enabled (do not pass -O).

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

find_python() {
    local candidates=()
    if [[ -n "${PYTHON:-}" ]]; then
        candidates+=("$PYTHON")
    fi
    candidates+=(
        /opt/homebrew/bin/python3.12
        /opt/homebrew/bin/python3.11
        /opt/homebrew/bin/python3.10
        /opt/homebrew/bin/python3
        python3.12
        python3.11
        python3.10
        python3
    )
    for py in "${candidates[@]}"; do
        if command -v "$py" >/dev/null 2>&1; then
            if "$py" -c "import sys; raise SystemExit(0 if sys.version_info >= (3, 10) else 1)" 2>/dev/null; then
                command -v "$py"
                return 0
            fi
        fi
    done
    return 1
}

PY="$(find_python)" || {
    echo "ERROR: Python 3.10+ is required (set PYTHON=/path/to/python3.10+)." >&2
    exit 1
}

echo "Using Python: $PY ($("$PY" --version))"
echo "=== [1/3] Atom rounding and subdivided prism verifier ==="
"$PY" -B "$SCRIPT_DIR/verifiers/verify_atoms.py"

echo "=== [2/3] Exact-cut hierarchy verifier (thirds, quarters, general gap, polygon-only) ==="
"$PY" -B "$SCRIPT_DIR/verifiers/verify_exact_cuts.py"

echo "=== [3/3] Half-integral domination and dual-potential verifier ==="
"$PY" -B "$SCRIPT_DIR/verifiers/verify_gamma_half.py"

echo "ALL VERIFIERS PASSED."
