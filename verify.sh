#!/usr/bin/env bash
# BrightBurrow Labs Discovery D05 — Offline Deterministic Verification Script
# Zero network calls. Reproduces all results, figures, and 4-page PDF brief,
# runs pre-registered 5-gate validation + full claim assertions, and confirms
# 0-byte SHA-256 drift across all tracked artifacts.

set -euo pipefail

REPO_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$REPO_DIR"

export PYTHONHASHSEED=0

if [ -n "${PYTHON_BIN:-}" ]; then
  PY="$PYTHON_BIN"
elif [ -x ".venv/bin/python3" ]; then
  PY=".venv/bin/python3"
elif python3 -c "import numpy, scipy, pandas, matplotlib, reportlab, pymupdf" >/dev/null 2>&1; then
  PY="python3"
else
  echo "[ERROR] Python 3 with packages from requirements.txt not found. Activate .venv or set PYTHON_BIN." >&2
  exit 2
fi

echo "=== [1/5] Pre-reproduction integrity, Gate 1-5, CSV, BibTeX & SHA256SUMS check ==="
"$PY" scripts/assert_claims.py --pre-check

echo "=== [2/5] Offline deterministic reproduction (results + 4x 300-DPI figures) ==="
"$PY" scripts/reproduce_all.py

echo "=== [3/5] Deterministic 4-page executive PDF brief build ==="
"$PY" scripts/build_brief_pdf.py

echo "=== [4/5] Standalone Gate 1-5 CLI check (6/6 negative controls + 5/5 core finalists) ==="
"$PY" scripts/immunotherapy_gates.py \
  --run-negative-controls \
  --candidates results/core_5gate_passing_finalists.json \
  --blacklist data/known_pediatric_surface_targets.json \
  --bibtex-file paper/refs.bib

echo "=== [5/5] Post-reproduction full claims, PDF text, privacy & 0-byte SHA256 drift audit ==="
"$PY" scripts/assert_claims.py

echo "[VERIFY.SH PASS] Discovery D05 verified with 0 FAIL and 0-byte SHA-256 drift."
