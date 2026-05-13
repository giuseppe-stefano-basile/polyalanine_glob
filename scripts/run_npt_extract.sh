#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck disable=SC1091
source "${SCRIPT_DIR}/common.sh"

load_config
setup_runtime
prepare_run_dirs
require_abs_file "SOLUTE_PDB" "${SOLUTE_PDB}"
require_abs_file "MACE_MODEL_FILE" "${MACE_MODEL_FILE}"

echo "=== ALA15 NPT setup/extraction ==="
echo "repo=${REPO_ROOT}"
echo "solute=${SOLUTE_PDB}"
echo "bulk_data=${BULK_DATA}"

if [[ ! -f "${BULK_DATA}" ]]; then
  "${PYTHON_BIN}" "${SCRIPT_DIR}/generate_bulk_ala15_npt.py" \
    --pdb "${SOLUTE_PDB}" \
    --nwater "${N_WATER_BULK}" \
    --rho-mol-a3 "${RHO0_MOL_A3}" \
    --rho-gcc "${RHO_GCC}" \
    --cut "${ATOM_OVERLAP_CUTOFF_A}" \
    --seed "${RANDOM_SEED}" \
    --type-order "C N O H" \
    --out "${BULK_DATA}"
else
  echo "[skip] bulk data exists: ${BULK_DATA}"
fi

phase1_restart="${NPT_RUN_DIR}/restart_npt_phase1_warmup.lammps"
phase2_restart="${NPT_RUN_DIR}/restart_npt_phase2_eq_final.lammps"
phase3_restart="${NPT_RUN_DIR}/restart_npt_phase3_prod_final.lammps"

if [[ ! -f "${phase1_restart}" ]]; then
  run_lammps "${KOKKOS_MIN_ARGS}" \
    -in "${REPO_ROOT}/lammps/npt/01_minimize_warmup.mace" \
    -var model_path "${MACE_MODEL_FILE}" \
    -var bulk_data "${BULK_DATA}" \
    -var run_dir "${NPT_RUN_DIR}" \
    -var log_file "${NPT_RUN_DIR}/logs/phase1_minimize_warmup.log" \
    -var warmup_steps "${NPT_WARMUP_25K_STEPS}" \
    -var ramp_steps "${NPT_RAMP_STEPS}" \
    2>&1 | tee "${NPT_RUN_DIR}/logs/phase1_minimize_warmup.stdout.log"
else
  echo "[skip] ${phase1_restart}"
fi

if [[ ! -f "${phase2_restart}" ]]; then
  run_lammps "${KOKKOS_NVT_ARGS}" \
    -in "${REPO_ROOT}/lammps/npt/02_npt_equilibration.mace" \
    -var model_path "${MACE_MODEL_FILE}" \
    -var run_dir "${NPT_RUN_DIR}" \
    -var log_file "${NPT_RUN_DIR}/logs/phase2_npt_eq.log" \
    -var eq_steps "${NPT_EQ_STEPS}" \
    -var temp_k "${TEMP_K}" \
    -var press_bar "${PRESS_BAR}" \
    -var dt_ps "${DT_PS}" \
    -var tdamp_ps "${THERMOSTAT_TDAMP_PS}" \
    -var pdamp_ps "${BAROSTAT_PDAMP_PS}" \
    2>&1 | tee "${NPT_RUN_DIR}/logs/phase2_npt_eq.stdout.log"
else
  echo "[skip] ${phase2_restart}"
fi

if [[ ! -f "${NPT_FINAL_DATA}" ]]; then
  run_lammps "${KOKKOS_NVT_ARGS}" \
    -in "${REPO_ROOT}/lammps/npt/03_npt_production.mace" \
    -var model_path "${MACE_MODEL_FILE}" \
    -var run_dir "${NPT_RUN_DIR}" \
    -var log_file "${NPT_RUN_DIR}/logs/phase3_npt_prod.log" \
    -var prod_steps "${NPT_PROD_STEPS}" \
    -var temp_k "${TEMP_K}" \
    -var press_bar "${PRESS_BAR}" \
    -var dt_ps "${DT_PS}" \
    -var tdamp_ps "${THERMOSTAT_TDAMP_PS}" \
    -var pdamp_ps "${BAROSTAT_PDAMP_PS}" \
    -var final_data "${NPT_FINAL_DATA}" \
    2>&1 | tee "${NPT_RUN_DIR}/logs/phase3_npt_prod.stdout.log"
else
  echo "[skip] ${NPT_FINAL_DATA}"
fi

"${PYTHON_BIN}" "${SCRIPT_DIR}/extract_npbc_pbc.py" \
  --npt-data "${NPT_FINAL_DATA}" \
  --sphere-r "${SPHERE_R_A}" \
  --cube-edge "${CUBE_EDGE_A}" \
  --sphere-out "${NPBC_DATA}" \
  --cube-out "${PBC_DATA}" \
  --verbose | tee "${NPT_RUN_DIR}/logs/extract_npbc_pbc.log"

echo "NPT/extraction complete"
echo "  NPBC: ${NPBC_DATA}"
echo "  PBC:  ${PBC_DATA}"
