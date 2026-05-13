#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 1 || ( "$1" != "npbc" && "$1" != "pbc" ) ]]; then
  echo "Usage: $0 npbc|pbc" >&2
  exit 2
fi

mode="$1"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck disable=SC1091
source "${SCRIPT_DIR}/common.sh"

load_config
setup_runtime
prepare_run_dirs
require_abs_file "MACE_MODEL_FILE" "${MACE_MODEL_FILE}"

case "${mode}" in
  npbc)
    run_dir="${NPBC_RUN_DIR}"
    template="${REPO_ROOT}/lammps/npbc/03_npbc_production_chunk.mace"
    restart_prefix="restart_npbc_prod_step_"
    completion="${run_dir}/NPBC_PRODUCTION_COMPLETE"
    extra_vars=(
      -var sphere_r "${SPHERE_R_A}"
      -var rho0 "${RHO0_MOL_A3}"
      -var dr "${DR_A}"
      -var nlayers "${NPBC_NLAYERS}"
      -var vdw_scale "${NPBC_VDW_SCALE}"
      -var vdwparm_file "${NPBC_VDWPARM_FILE}"
      -var gau_file "${NPBC_GAU_FILE}"
      -var dens_stride "${DENS_STRIDE}"
    )
    require_abs_file "NPBC_VDWPARM_FILE" "${NPBC_VDWPARM_FILE}"
    [[ -n "${NPBC_GAU_FILE:-}" ]] || die "NPBC_GAU_FILE must point to your actual R20 bias"
    require_abs_file "NPBC_GAU_FILE" "${NPBC_GAU_FILE}"
    ;;
  pbc)
    run_dir="${PBC_RUN_DIR}"
    template="${REPO_ROOT}/lammps/pbc/03_pbc_production_chunk.mace"
    restart_prefix="restart_pbc_prod_step_"
    completion="${run_dir}/PBC_PRODUCTION_COMPLETE"
    extra_vars=()
    ;;
esac

restart_dir="${run_dir}/restarts"
mkdir -p "${restart_dir}" "${run_dir}/chunks" "${run_dir}/logs"

latest_restart=""
latest_step=-1
shopt -s nullglob
for path in "${restart_dir}/${restart_prefix}"*.lammps; do
  base="$(basename "${path}")"
  step="${base#${restart_prefix}}"
  step="${step%.lammps}"
  if [[ "${step}" =~ ^[0-9]+$ && "${step}" -gt "${latest_step}" ]]; then
    latest_step="${step}"
    latest_restart="${path}"
  fi
done
shopt -u nullglob

[[ -n "${latest_restart}" ]] || die "no restart found in ${restart_dir}; run ${mode} equilibration first"

if [[ "${latest_step}" -ge "${PROD_TOTAL_STEPS}" ]]; then
  date > "${completion}"
  echo "${mode} production already complete at step ${latest_step}"
  exit 0
fi

chunk_start="${latest_step}"
chunk_stop=$(( latest_step + PROD_CHUNK_STEPS ))
if [[ "${chunk_stop}" -gt "${PROD_TOTAL_STEPS}" ]]; then
  chunk_stop="${PROD_TOTAL_STEPS}"
fi

chunk_name="$(printf 'chunk_%08d_%08d' "${chunk_start}" "${chunk_stop}")"
chunk_dir="${run_dir}/chunks/${chunk_name}"
mkdir -p "${chunk_dir}"

echo "=== ${mode} production chunk ==="
echo "restart=${latest_restart}"
echo "start=${chunk_start}"
echo "stop=${chunk_stop}"
echo "chunk_dir=${chunk_dir}"

run_lammps "${KOKKOS_NVT_ARGS}" \
  -in "${template}" \
  -var model_path "${MACE_MODEL_FILE}" \
  -var run_dir "${run_dir}" \
  -var chunk_dir "${chunk_dir}" \
  -var log_file "${chunk_dir}/${mode}_prod_${chunk_start}_${chunk_stop}.log" \
  -var start_restart "${latest_restart}" \
  -var restart_pattern "${restart_dir}/${restart_prefix}*.lammps" \
  -var chunk_stop "${chunk_stop}" \
  -var restart_stride "${PROD_RESTART_STRIDE}" \
  -var thermo_stride "${THERMO_STRIDE}" \
  -var dump_stride "${DUMP_STRIDE}" \
  -var temp_k "${TEMP_K}" \
  -var dt_ps "${DT_PS}" \
  -var tdamp_ps "${THERMOSTAT_TDAMP_PS}" \
  -var anchor_k "${SOLUTE_ANCHOR_K}" \
  "${extra_vars[@]}" \
  2>&1 | tee "${chunk_dir}/${mode}_prod_${chunk_start}_${chunk_stop}.stdout.log"

if [[ "${chunk_stop}" -ge "${PROD_TOTAL_STEPS}" ]]; then
  date > "${completion}"
  echo "${mode} production complete"
fi
