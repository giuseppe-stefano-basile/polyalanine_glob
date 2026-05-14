#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 1 ]]; then
  echo "Usage: $0 npt|npbc-eq|pbc-eq|npbc-chunk|pbc-chunk" >&2
  exit 2
fi

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck disable=SC1091
source "${SCRIPT_DIR}/common.sh"
load_config
export ALA15_SCRIPT_DIR="${ALA15_SCRIPT_DIR:-${REPO_ROOT}/scripts}"

[[ "${SLURM_ACCOUNT}" != "<YOUR_ACCOUNT>" ]] || die "Set SLURM_ACCOUNT in ${ALA15_CONFIG_FILE}"

case "$1" in
  npt) job="${REPO_ROOT}/slurm/npt_extract.sbatch"; name="ala15_npt_extract" ;;
  npbc-eq) job="${REPO_ROOT}/slurm/npbc_equilibration.sbatch"; name="ala15_npbc_eq" ;;
  pbc-eq) job="${REPO_ROOT}/slurm/pbc_equilibration.sbatch"; name="ala15_pbc_eq" ;;
  npbc-chunk) job="${REPO_ROOT}/slurm/npbc_prod_chunk.sbatch"; name="ala15_npbc_chunk" ;;
  pbc-chunk) job="${REPO_ROOT}/slurm/pbc_prod_chunk.sbatch"; name="ala15_pbc_chunk" ;;
  *) echo "Unknown job: $1" >&2; exit 2 ;;
esac

mkdir -p "${REPO_ROOT}/logs"
export REPO_ROOT ALA15_CONFIG_FILE ALA15_SCRIPT_DIR
sbatch \
  --job-name "${name}" \
  --time "${SLURM_TIME}" \
  --partition "${SLURM_PARTITION}" \
  --account "${SLURM_ACCOUNT}" \
  --gres "gpu:${SLURM_GPUS}" \
  --cpus-per-task "${SLURM_CPUS_PER_TASK}" \
  --output "${REPO_ROOT}/logs/${name}_%j.out" \
  "${job}"
