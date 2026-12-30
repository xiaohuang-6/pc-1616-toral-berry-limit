#!/usr/bin/env bash
set -euo pipefail

# Refuse optimized Python environments immediately with literal exit code 2.
case "${PYTHONOPTIMIZE:-}" in
  ""|0) ;;
  *)
    echo "ERROR: PYTHONOPTIMIZE=${PYTHONOPTIMIZE} is forbidden." >&2
    exit 2
    ;;
esac
export PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$ROOT"

# Verify python3 refuses -O explicitly (exit code 2).
set +e
python3 -O scripts/prove_theorem_1.py >/dev/null 2>&1
RC_O=$?
set -e
if [ "$RC_O" -ne 2 ]; then
  echo "ERROR: expected exit code 2 from python3 -O, got $RC_O" >&2
  exit 1
fi

# Run all theorem derivations and dynamic audit deterministically.
python3 -B scripts/prove_theorem_1.py
python3 -B scripts/prove_theorem_2.py
python3 -B scripts/prove_theorem_3.py
python3 -B scripts/prove_theorem_4.py
python3 -B scripts/prove_theorem_5.py
python3 -B scripts/audit_literature.py

# Independent zero-warning ISO C++17 cross-check.
BIN="$ROOT/src/crosscheck_bin"
g++ -std=c++17 -O2 -Wall -Wextra -Werror "$ROOT/src/crosscheck.cpp" -o "$BIN"
"$BIN"
rm -f "$BIN"

# Adversarial tamper suite.
python3 -B tests/tamper_suite.py

# Manifest SHA-256 verification and hygiene / leak / bytecode gate.
python3 -B scripts/build_manifest.py verify
python3 -B scripts/check_hygiene.py

echo "VERIFY_ALL=PASS"
