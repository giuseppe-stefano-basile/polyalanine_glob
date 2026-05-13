#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck disable=SC1091
source "${SCRIPT_DIR}/common.sh"

load_config
setup_runtime
prepare_run_dirs
require_abs_file "MACE_MODEL_FILE" "${MACE_MODEL_FILE}"
require_abs_file "NPBC_DATA" "${NPBC_DATA}"
require_abs_file "NPBC_VDWPARM_FILE" "${NPBC_VDWPARM_FILE}"
[[ -n "${NPBC_GAU_FILE:-}" ]] || die "NPBC_GAU_FILE must point to your actual R20 bias"
require_abs_file "NPBC_GAU_FILE" "${NPBC_GAU_FILE}"

min_restart="${NPBC_RUN_DIR}/restart_npbc_minimize.lammps"
eq_restart="${NPBC_RUN_DIR}/restart_npbc_eq_final.lammps"
prod0_restart="${NPBC_RUN_DIR}/restarts/restart_npbc_prod_step_0.lammps"

echo "=== NPBC minimize/equilibration ==="
echo "data=${NPBC_DATA}"
echo "gau=${NPBC_GAU_FILE}"
echo "vdw=${NPBC_VDWPARM_FILE}"

if [[ ! -f "${min_restart}" ]]; then
  run_lammps "${KOKKOS_MIN_ARGS}" \
    -in "${REPO_ROOT}/lammps/npbc/01_npbc_minimize.mace" \
    -var model_path "${MACE_MODEL_FILE}" \
    -var input_data "${NPBC_DATA}" \
    -var run_dir "${NPBC_RUN_DIR}" \
    -var log_file "${NPBC_RUN_DIR}/logs/npbc_minimize.log" \
    -var sphere_r "${SPHERE_R_A}" \
    2>&1 | tee "${NPBC_RUN_DIR}/logs/npbc_minimize.stdout.log"
else
  echo "[skip] ${min_restart}"
fi

if [[ ! -f "${prod0_restart}" ]]; then
  run_lammps "${KOKKOS_NVT_ARGS}" \
    -in "${REPO_ROOT}/lammps/npbc/02_npbc_equilibration.mace" \
    -var model_path "${MACE_MODEL_FILE}" \
    -var run_dir "${NPBC_RUN_DIR}" \
    -var log_file "${NPBC_RUN_DIR}/logs/npbc_equilibration.log" \
    -var sphere_r "${SPHERE_R_A}" \
    -var rho0 "${RHO0_MOL_A3}" \
    -var dr "${DR_A}" \
    -var nlayers "${NPBC_NLAYERS}" \
    -var vdw_scale "${NPBC_VDW_SCALE}" \
    -var vdwparm_file "${NPBC_VDWPARM_FILE}" \
    -var gau_file "${NPBC_GAU_FILE}" \
    -var eq_steps "${EXTRACTED_EQ_STEPS}" \
    -var temp_k "${TEMP_K}" \
    -var dt_ps "${DT_PS}" \
    -var tdamp_ps "${THERMOSTAT_TDAMP_PS}" \
    -var anchor_k "${SOLUTE_ANCHOR_K}" \
    -var dens_stride "${DENS_STRIDE}" \
    2>&1 | tee "${NPBC_RUN_DIR}/logs/npbc_equilibration.stdout.log"
else
  echo "[skip] ${prod0_restart}"
fi

[[ -f "${eq_restart}" ]] || die "missing expected NPBC eq restart: ${eq_restart}"
[[ -f "${prod0_restart}" ]] || die "missing expected production seed restart: ${prod0_restart}"
echo "NPBC equilibration complete"
