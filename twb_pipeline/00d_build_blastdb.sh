#!/bin/bash
# (Re)build the BLAST indexes SpecImmune expects under ${DB}, using the BLAST from ${BLAST_ENV}.
# Needed because blast 2.5.0 in the SpecImmune env cannot load (libnsl.so.1 missing), so make_db.py
# silently skipped every makeblastdb call. Output names mirror scripts/make_db.py:
#   <cls>/<G>/<G>.fasta     -> <cls>/<G>/<G>
#   <cls>/<X>.full.fasta    -> <cls>/<X>.full
#   IG_TR/IG_TR.fasta       -> IG_TR/IG_TR.fasta
# Usage: bash 00d_build_blastdb.sh [class ...]      (default: all classes present in ${DB})
set -euo pipefail
source "${CONFIG:-$(dirname "$0")/config.sh}"
module load miniconda3/26.1.1
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "${BLAST_ENV}"

mkdb() {  # $1 = fasta, $2 = output prefix; skip if already built and newer than the fasta
    if [ -s "$2.ndb" ] && [ "$2.ndb" -nt "$1" ]; then return; fi
    makeblastdb -in "$1" -dbtype nucl -parse_seqids -out "$2" > "$2.makeblastdb.log" 2>&1 \
        || { echo "FAILED: $1 (see $2.makeblastdb.log)"; return 1; }
}

CLASSES=${*:-$(cd "${DB}" && ls -d */ | tr -d /)}
for cls in ${CLASSES}; do
    n=0
    for d in "${DB}/${cls}"/*/; do
        g=$(basename "$d")
        [ -s "$d/$g.fasta" ] && { mkdb "$d/$g.fasta" "$d/$g"; n=$((n+1)); }
    done
    for f in "${DB}/${cls}"/*.full.fasta; do
        [ -s "$f" ] && { mkdb "$f" "${f%.fasta}"; n=$((n+1)); }
    done
    [ "${cls}" = IG_TR ] && [ -s "${DB}/IG_TR/IG_TR.fasta" ] && { mkdb "${DB}/IG_TR/IG_TR.fasta" "${DB}/IG_TR/IG_TR.fasta"; n=$((n+1)); }
    echo "[blastdb] ${cls}: ${n} databases ok"
done
