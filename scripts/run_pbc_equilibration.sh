#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck disable=SC1091
source "${SCRIPT_DIR}/common.sh"

load_config
setup_runtime
prepare_run_dirs
require_abs_file "MACE_MODEL_FILE" "${MACE_MODEL_FILE}"
require_abs_file "PBC_DATA" "${PBC_DATA}"

min_restart="${PBC_RUN_DIR}/restart_pbc_minimize.lammps"
eq_restart="${PBC_RUN_DIR}/restart_pbc_eq_final.lammps"
prod0_restart="${PBC_RUN_DIR}/restarts/restart_pbc_prod_step_0.lammps"

echo "=== PBC minimize/equilibration ==="
echo "data=${PBC_DATA}"

if [[ ! -f "${min_restart}" ]]; then
  run_lammps "${KOKKOS_MIN_ARGS}" \
    -in "${REPO_ROOT}/lammps/pbc/01_pbc_minimize.mace" \
    -var model_path "${MACE_MODEL_FILE}" \
    -var input_data "${PBC_DATA}" \
    -var run_dir "${PBC_RUN_DIR}" \
    -var log_file "${PBC_RUN_DIR}/logs/pbc_minimize.log" \
    2>&1 | tee "${PBC_RUN_DIR}/logs/pbc_minimize.stdout.log"
else
  echo "[skip] ${min_restart}"
fi

if [[ ! -f "${prod0_restart}" ]]; then
  run_lammps "${KOKKOS_NVT_ARGS}" \
    -in "${REPO_ROOT}/lammps/pbc/02_pbc_equilibration.mace" \
    -var model_path "${MACE_MODEL_FILE}" \
    -var run_dir "${PBC_RUN_DIR}" \
    -var log_file "${PBC_RUN_DIR}/logs/pbc_equilibration.log" \
    -var eq_steps "${EXTRACTED_EQ_STEPS}" \
    -var temp_k "${TEMP_K}" \
    -var dt_ps "${DT_PS}" \
    -var tdamp_ps "${THERMOSTAT_TDAMP_PS}" \
    -var anchor_k "${SOLUTE_ANCHOR_K}" \
    2>&1 | tee "${PBC_RUN_DIR}/logs/pbc_equilibration.stdout.log"
else
  echo "[skip] ${prod0_restart}"
fi

[[ -f "${eq_restart}" ]] || die "missing expected PBC eq restart: ${eq_restart}"
[[ -f "${prod0_restart}" ]] || die "missing expected production seed restart: ${prod0_restart}"
echo "PBC equilibration complete"
