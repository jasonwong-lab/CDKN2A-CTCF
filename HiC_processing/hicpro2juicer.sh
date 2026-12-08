#!/bin/bash
# HiC-Pro pairs to Juicer.

: "${CDKN2B_PROJECT:?Set CDKN2B_PROJECT}"
: "${CDKN2B_REF:?Set CDKN2B_REF}"
: "${CDKN2B_HICPRO_OUT:?Set CDKN2B_HICPRO_OUT}"

hic2juice="${CDKN2B_HICPRO_BIN:-${CDKN2B_PROJECT}/HiC-Pro_3.1.0/bin}/utils/hicpro2juicebox.sh"
genomesize="${CDKN2B_REF}/chrom_hg38.sizes"
juicertool="${CDKN2B_PROJECT}/juicer/juicer/CPU/common/juicer_tools.1.9.9_jcuda.0.8.jar"
out="${CDKN2B_PROJECT}/juicer_hic_files"

"${hic2juice}" -i "${CDKN2B_HICPRO_OUT}/hic_results/data/2690/2690.allValidPairs" \
    -g "${genomesize}" -j "${juicertool}" -o "${out}"
"${hic2juice}" -i "${CDKN2B_HICPRO_OUT}/hic_results/data/2696/2696.allValidPairs" \
    -g "${genomesize}" -j "${juicertool}" -o "${out}"
