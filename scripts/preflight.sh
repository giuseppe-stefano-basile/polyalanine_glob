#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck disable=SC1091
source "${SCRIPT_DIR}/common.sh"

load_config
setup_runtime
prepare_run_dirs

require_abs_file "MACE_MODEL_FILE" "${MACE_MODEL_FILE}"
require_abs_file "NPBC_VDWPARM_FILE" "${NPBC_VDWPARM_FILE}"
require_abs_file "SOLUTE_PDB" "${SOLUTE_PDB}"
require_abs_file "ALA15_CONFIG_FILE" "${ALA15_CONFIG_FILE}"
[[ -n "${NPBC_GAU_FILE:-}" ]] || die "NPBC_GAU_FILE must be set to your actual R20 bias"
require_abs_file "NPBC_GAU_FILE" "${NPBC_GAU_FILE}"
check_lammps_runtime

"${PYTHON_BIN}" "${SCRIPT_DIR}/validate_pdb_geometry.py" \
  --pdb "${SOLUTE_PDB}" \
  --max-r 15.0 \
  --report "${SYSTEMS_DIR}/ala15_capped_helix.validation.txt"

vdw_layers="$(awk 'NF {print $1; exit}' "${NPBC_VDWPARM_FILE}")"
gau_lines="$(awk 'NF && $1 !~ /^#/ {n++} END {print n+0}' "${NPBC_GAU_FILE}")"
[[ "${vdw_layers}" == "${NPBC_NLAYERS}" ]] || die "VDW layers ${vdw_layers}, expected ${NPBC_NLAYERS}"
[[ "${gau_lines}" == "${NPBC_NLAYERS}" ]] || die "GAU lines ${gau_lines}, expected ${NPBC_NLAYERS}"

echo "Preflight OK"
echo "  repo:       ${REPO_ROOT}"
echo "  lammps:     ${LMP_BIN}"
echo "  model:      ${MACE_MODEL_FILE}"
echo "  npbc gau:   ${NPBC_GAU_FILE}"
echo "  npbc vdw:   ${NPBC_VDWPARM_FILE}"
