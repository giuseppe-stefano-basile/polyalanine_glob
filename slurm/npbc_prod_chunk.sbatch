#!/usr/bin/env bash
#SBATCH --job-name=ala15_npbc_chunk
#SBATCH --time=23:30:00
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=16
#SBATCH --partition=boost_usr_prod

set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"
export ALA15_CONFIG_FILE="${ALA15_CONFIG_FILE:-${REPO_ROOT}/configs/leonardo.env}"
bash "${REPO_ROOT}/scripts/run_production_chunk.sh" npbc
