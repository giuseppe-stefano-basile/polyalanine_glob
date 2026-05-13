#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck disable=SC1091
source "${SCRIPT_DIR}/common.sh"

load_config
mkdir -p "${SYSTEMS_DIR}"

leap_in="${SYSTEMS_DIR}/build_ala15_capped_helix.leap"
leap_log="${SYSTEMS_DIR}/build_ala15_capped_helix.leap.log"
out_pdb="${SOLUTE_PDB}"

cat > "${leap_in}" <<'EOF'
source leaprc.protein.ff14SB
mol = sequence { ACE ALA ALA ALA ALA ALA ALA ALA ALA ALA ALA ALA ALA ALA ALA ALA NME }
impose mol { { 2 16 } } { { "N" "CA" "C" "N" -47.0 } { "C" "N" "CA" "C" -57.0 } }
savepdb mol ala15_capped_helix.pdb
quit
EOF

work_dir="${SYSTEMS_DIR}/_tleap_build"
rm -rf "${work_dir}"
mkdir -p "${work_dir}"
cp "${leap_in}" "${work_dir}/build.leap"

(
  cd "${work_dir}"
  "${TLEAP_BIN}" -f build.leap > "${leap_log}" 2>&1
)

cp "${work_dir}/ala15_capped_helix.pdb" "${out_pdb}"

python_bin="${PYTHON_BIN:-}"
if [[ -z "${python_bin}" ]]; then
  if command -v python >/dev/null 2>&1; then
    python_bin="$(command -v python)"
  else
    python_bin="$(command -v python3)"
  fi
fi

"${python_bin}" "${SCRIPT_DIR}/validate_pdb_geometry.py" \
  --pdb "${out_pdb}" \
  --max-r 15.0 \
  --report "${SYSTEMS_DIR}/ala15_capped_helix.validation.txt"

echo "Wrote ${out_pdb}"
