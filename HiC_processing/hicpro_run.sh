#!/bin/bash
# Run HiC-Pro.

: "${CDKN2B_PROJECT:?Set CDKN2B_PROJECT}"
: "${CDKN2B_FASTQ:?Set CDKN2B_FASTQ}"
: "${CDKN2B_HICPRO_OUT:?Set CDKN2B_HICPRO_OUT}"

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
HICPRO_BIN="${CDKN2B_HICPRO:-${CDKN2B_PROJECT}/HiC-Pro_3.1.0/bin/HiC-Pro}"
INPUT_DIR="${CDKN2B_FASTQ}"
OUTPUT_DIR="${CDKN2B_HICPRO_OUT}"
CONFIG_FILE="${ROOT}/processing/hicpro_config/2690_2696_hg38_config_hicpro.txt"

if [ ! -f "${HICPRO_BIN}" ]; then
    echo "Error: HiC-Pro binary not found"
    exit 1
fi

echo "Starting HiC-Pro analysis..."
"${HICPRO_BIN}" -i "${INPUT_DIR}" -o "${OUTPUT_DIR}" -c "${CONFIG_FILE}"
status=$?
if [ "${status}" -eq 0 ]; then
    echo "HiC-Pro analysis completed successfully"
else
    echo "Error: HiC-Pro analysis failed"
    exit 1
fi
