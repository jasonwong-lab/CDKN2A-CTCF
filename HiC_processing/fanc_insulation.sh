#!/bin/bash
# FAN-C insulation.
set -euo pipefail

: "${CDKN2B_PROJECT:?Set CDKN2B_PROJECT}"

fanc="${FANC:-fanc}"
hic_dir="${CDKN2B_HIC_DIR:-${CDKN2B_PROJECT}/FAN-C/1.ImportFromJuicerNorm}"
out_dir="${CDKN2B_INSULATION_DIR:-${CDKN2B_PROJECT}/highRes/insulation_25kb}"
# hg38 chr9
region="${CDKN2B_REGION:-9:1-138394717}"
windows="1000000 1500000 2000000 2500000 3000000 3500000 4000000"

mkdir -p "${out_dir}"

for name in 2690_norm 2696_norm BJ_replicate1 BJ_replicate2; do
    hic="${hic_dir}/${name}.hic"
    prefix="${out_dir}/${name}"
    if [ ! -f "${hic}" ]; then
        echo "Missing ${hic}" >&2
        exit 1
    fi
    "${fanc}" insulation "${hic}@25kb@VC_SQRT" "${prefix}.insulation" \
        -w ${windows} -g -r "${region}"
    "${fanc}" insulation "${prefix}.insulation" -o bed
done
