#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"
out="${1:-${REPO_ROOT}_leonardo.tar.gz}"

tar \
  --exclude='./runs' \
  --exclude='./logs' \
  --exclude='./analysis/*.csv' \
  --exclude='./analysis/*.png' \
  --exclude='./scripts/__pycache__' \
  -C "${REPO_ROOT}" \
  -czf "${out}" \
  .

echo "Wrote ${out}"
