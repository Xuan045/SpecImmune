#!/bin/bash
# Build samples.tsv from all haplotagged BAMs under LRS_DIR
set -euo pipefail
source "$(dirname "$0")/config.sh"
: > "${SAMPLE_SHEET}"
for bam in "${LRS_DIR}"/*/merged_haplotagged_bam/*.GRCh38.haplotagged.bam; do
    s=$(basename "${bam}" .GRCh38.haplotagged.bam)
    [ -f "${bam}.bai" ] || { echo "WARN: no index for ${s}, skipped" >&2; continue; }
    printf "%s\t%s\n" "${s}" "${bam}" >> "${SAMPLE_SHEET}"
done
echo "$(wc -l < "${SAMPLE_SHEET}") samples -> ${SAMPLE_SHEET}"
