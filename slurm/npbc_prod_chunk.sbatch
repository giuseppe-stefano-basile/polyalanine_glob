#!/usr/bin/env bash
#SBATCH --job-name=ala15_npbc_chunk
#SBATCH --time=23:30:00
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=16
#SBATCH --partition=boost_usr_prod

set -euo pipefail
export REPO_ROOT="${REPO_ROOT:-/leonardo/home/userexternal/gbasile0/polyalanine_glob}"
export ALA15_SCRIPT_DIR="${ALA15_SCRIPT_DIR:-${REPO_ROOT}/scripts}"
export ALA15_CONFIG_FILE="${ALA15_CONFIG_FILE:-${REPO_ROOT}/configs/leonardo.env}"
bash "${ALA15_SCRIPT_DIR}/run_production_chunk.sh" npbc
