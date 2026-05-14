#!/usr/bin/env bash
# Shared helpers for the ALA15 NPBC/PBC workflow.

set -euo pipefail

die() {
  echo "ERROR: $*" >&2
  exit 1
}

script_dir() {
  if [[ -n "${ALA15_SCRIPT_DIR:-}" ]]; then
    printf "%s\n" "${ALA15_SCRIPT_DIR}"
    return
  fi
  if [[ -n "${SCRIPT_DIR:-}" ]]; then
    printf "%s\n" "${SCRIPT_DIR}"
    return
  fi
  cd "$(dirname "${BASH_SOURCE[0]}")" && pwd
}

load_config() {
  local here default_config
  here="$(script_dir)"
  default_config="$(cd "${here}/../configs" && pwd)/leonardo.env"
  export ALA15_CONFIG_FILE="${ALA15_CONFIG_FILE:-${default_config}}"
  [[ -f "${ALA15_CONFIG_FILE}" ]] || die "missing config: ${ALA15_CONFIG_FILE}"
  # shellcheck disable=SC1090
  source "${ALA15_CONFIG_FILE}"
  [[ -n "${REPO_ROOT:-}" ]] || die "REPO_ROOT is not set"
  [[ "${REPO_ROOT}" = /* ]] || die "REPO_ROOT must be absolute: ${REPO_ROOT}"

  export SYSTEMS_DIR="${REPO_ROOT}/systems"
  export RUNS_DIR="${REPO_ROOT}/runs"
  export NPT_RUN_DIR="${RUNS_DIR}/npt"
  export NPBC_RUN_DIR="${RUNS_DIR}/npbc"
  export PBC_RUN_DIR="${RUNS_DIR}/pbc"
  export BULK_DATA="${NPT_RUN_DIR}/data/bulk_water_ala15_npt.data"
  export NPT_FINAL_DATA="${NPT_RUN_DIR}/data/bulk_water_ala15_npt_final.data"
  export NPBC_DATA="${NPT_RUN_DIR}/data/ala15_cavity_R20_from_npt.data"
  export PBC_DATA="${NPT_RUN_DIR}/data/ala15_pbc_cube40_from_npt.data"
  export SOLUTE_PDB="${SYSTEMS_DIR}/ala15_capped_helix.pdb"
}

require_abs_file() {
  local label="$1" path="$2"
  [[ -n "${path}" ]] || die "${label} is empty"
  [[ "${path}" = /* ]] || die "${label} must be absolute: ${path}"
  [[ -f "${path}" ]] || die "${label} does not exist: ${path}"
}

require_abs_executable() {
  local label="$1" path="$2"
  [[ -n "${path}" ]] || die "${label} is empty"
  [[ "${path}" = /* ]] || die "${label} must be absolute: ${path}"
  [[ -x "${path}" ]] || die "${label} is not executable: ${path}"
}

prepend_path() {
  local value="$1" current="${2:-}"
  if [[ -z "${value}" ]]; then
    printf "%s" "${current}"
  elif [[ -z "${current}" ]]; then
    printf "%s" "${value}"
  else
    printf "%s:%s" "${value}" "${current}"
  fi
}

load_leonardo_modules() {
  if ! type module >/dev/null 2>&1 && [[ -f /etc/profile.d/modules.sh ]]; then
    # shellcheck disable=SC1091
    source /etc/profile.d/modules.sh
  fi
  type module >/dev/null 2>&1 || return 0

  if [[ "${LEONARDO_MODULE_PURGE:-1}" == "1" ]]; then
    module purge
  fi

  local mod
  for mod in "${MKL_MODULE:-}" "${GSL_MODULE:-}" "${MPI_MODULE:-}" "${CMAKE_MODULE:-}" "${CUDA_MODULE:-}" "${PYTHON_MODULE:-}"; do
    [[ -n "${mod}" ]] && module load "${mod}"
  done
}

activate_mace_environment() {
  if [[ -n "${MACE_VENV_PATH:-}" && -f "${MACE_VENV_PATH}/bin/activate" ]]; then
    local restore_nounset=0
    case "$-" in *u*) restore_nounset=1; set +u ;; esac
    # shellcheck disable=SC1090
    source "${MACE_VENV_PATH}/bin/activate"
    [[ "${restore_nounset}" -eq 1 ]] && set -u
  fi
}

configure_runtime_paths() {
  if [[ -n "${PLUMED_ROOT:-}" ]]; then
    export PATH="$(prepend_path "${PLUMED_ROOT}/bin" "${PATH:-}")"
    export LD_LIBRARY_PATH="$(prepend_path "${PLUMED_ROOT}/lib" "${LD_LIBRARY_PATH:-}")"
  fi
  if [[ -n "${LAMMPS_ROOT:-}" ]]; then
    [[ -d "${LAMMPS_ROOT}/bin" ]] && export PATH="$(prepend_path "${LAMMPS_ROOT}/bin" "${PATH:-}")"
    [[ -d "${LAMMPS_ROOT}/lib" ]] && export LD_LIBRARY_PATH="$(prepend_path "${LAMMPS_ROOT}/lib" "${LD_LIBRARY_PATH:-}")"
    [[ -d "${LAMMPS_ROOT}/lib64" ]] && export LD_LIBRARY_PATH="$(prepend_path "${LAMMPS_ROOT}/lib64" "${LD_LIBRARY_PATH:-}")"
  fi
  if [[ -n "${LMP_LIBRARY_PATH:-}" ]]; then
    local old_ifs candidate
    old_ifs="${IFS}"
    IFS=":"
    for candidate in ${LMP_LIBRARY_PATH}; do
      [[ -d "${candidate}" ]] && export LD_LIBRARY_PATH="$(prepend_path "${candidate}" "${LD_LIBRARY_PATH:-}")"
    done
    IFS="${old_ifs}"
  fi
  [[ -n "${PYLIBDIR:-}" ]] && export LD_LIBRARY_PATH="$(prepend_path "${PYLIBDIR}" "${LD_LIBRARY_PATH:-}")"
  export OMP_NUM_THREADS CUDA_VISIBLE_DEVICES
}

resolve_python_bin() {
  if command -v python >/dev/null 2>&1; then
    PYTHON_BIN="$(command -v python)"
  elif command -v python3 >/dev/null 2>&1; then
    PYTHON_BIN="$(command -v python3)"
  else
    die "No Python interpreter available"
  fi
  export PYTHON_BIN
}

setup_runtime() {
  load_leonardo_modules
  activate_mace_environment
  configure_runtime_paths
  resolve_python_bin
}

prepare_run_dirs() {
  mkdir -p \
    "${NPT_RUN_DIR}/data" "${NPT_RUN_DIR}/logs" \
    "${NPBC_RUN_DIR}/logs" "${NPBC_RUN_DIR}/restarts" "${NPBC_RUN_DIR}/chunks" \
    "${PBC_RUN_DIR}/logs" "${PBC_RUN_DIR}/restarts" "${PBC_RUN_DIR}/chunks" \
    "${REPO_ROOT}/analysis"
}

check_lammps_runtime() {
  require_abs_executable "LMP_BIN" "${LMP_BIN}"
  if command -v ldd >/dev/null 2>&1; then
    local ldd_output
    ldd_output="$(ldd "${LMP_BIN}" 2>&1 || true)"
    if grep -q "not found" <<< "${ldd_output}"; then
      echo "${ldd_output}" | grep "not found" >&2
      die "LAMMPS runtime libraries are missing"
    fi
  fi
}

run_lammps() {
  local args="$1"
  shift
  check_lammps_runtime
  "${LMP_BIN}" ${args} "$@"
}
