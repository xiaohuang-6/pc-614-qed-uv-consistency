#!/usr/bin/env bash
set -euo pipefail

if [[ "${PYTHONOPTIMIZE:-}" != "" ]]; then
  echo "REFUSED: PYTHONOPTIMIZE must not be set (python3 -O is refused)." >&2
  exit 2
fi

export PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export BLIS_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
export FLINT_NUM_THREADS=1

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$ROOT"

python3 -B scripts/check_all.py
