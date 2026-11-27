#!/bin/bash
#SBATCH -J SpecImmune_prep
#SBATCH -p ngs32g
#SBATCH -c 4
#SBATCH --mem=32G
#SBATCH -t 4:00:00
# One-time reference prep, run before the typing arrays (02_submit.sh submits it automatically if needed).
#   bash/sbatch 00c_prepare_refs.sbatch hg38   no-alt hg38 + samtools faidx + bwa index   (CYP, IG_TR)
#   bash/sbatch 00c_prepare_refs.sbatch cyp    CYP allele database from PharmVar FASTA     (CYP)
#   no argument = both
# bwa index must exist BEFORE typing jobs start; otherwise every SpecImmune task runs
# `bwa index hg38` itself on the same files at the same time and corrupts them.
set -euo pipefail
source "${CONFIG:?CONFIG not set, submit via 02_submit.sh}"
module load miniconda3/26.1.1
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "${CONDA_ENV}"
WHAT=${1:-all}
REFDIR=$(dirname "${HG38}"); mkdir -p "${REFDIR}"

if [[ "${WHAT}" == all || "${WHAT}" == hg38 ]]; then
    if [ ! -s "${HG38}" ]; then
        for f in hg38_no_alt.fa hg38_no_alt.dict; do
            wget -q -c -O "${REFDIR}/${f}" "https://zenodo.org/api/records/14722796/files/${f}/content"
        done
    fi
    [ -s "${HG38}.fai" ] || samtools faidx "${HG38}"
    if [ ! -s "${HG38}.sa" ]; then
        # build under a temporary prefix, then rename: the .sa file (written last) marks a complete index
        echo "[$(date)] bwa index ${HG38} (about 1 h)"
        rm -f "${HG38}".tmp.{amb,ann,bwt,pac,sa}
        bwa index -a bwtsw -p "${HG38}.tmp" "${HG38}"
        for e in amb ann bwt pac sa; do mv "${HG38}.tmp.${e}" "${HG38}.${e}"; done
    fi
    echo "[$(date)] hg38 ready: ${HG38}"
fi

if [[ "${WHAT}" == all || "${WHAT}" == cyp ]]; then
    NSEQ=$(grep -c '^>' "${DB}/CYP/CYP.full.fasta" 2>/dev/null || true)
    if [ "${NSEQ:-0}" -le 1 ]; then
        mapfile -t FA < <(find "${PHARMVAR_DIR}" -type f \( -name "*.fasta" -o -name "*.fa" \))
        [ ${#FA[@]} -gt 0 ] || { echo "ERROR: no FASTA under ${PHARMVAR_DIR}; download PharmVar with sequences (see config.sh)"; exit 1; }
        cat "${FA[@]}" > "${REFDIR}/CYP.all.fasta"
        echo "[$(date)] $(grep -c '^>' "${REFDIR}/CYP.all.fasta") PharmVar sequences from ${#FA[@]} files"
        rm -rf "${DB}/CYP"
        # make_db.py calls makeblastdb, so put the working BLAST first on PATH
        BLAST_BIN=$(conda run -n "${BLAST_ENV}" bash -c 'dirname $(command -v makeblastdb)')
        cd "${SPECIMMUNE}"
        PATH="${BLAST_BIN}:${PATH}" python scripts/make_db.py -o "${DB}" -i CYP --CYP_fa "${REFDIR}/CYP.all.fasta"
        NSEQ=$(grep -c '^>' "${DB}/CYP/CYP.full.fasta")
        [ "${NSEQ}" -gt 1 ] || { echo "ERROR: CYP db has only ${NSEQ} sequence(s)"; exit 1; }
        ls "${DB}/CYP/CYP.full".n* > /dev/null || { echo "ERROR: CYP BLAST db missing"; exit 1; }
    fi
    echo "[$(date)] CYP db ready: ${DB}/CYP (${NSEQ} sequences)"
fi
