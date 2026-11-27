#!/bin/bash
#SBATCH -J SpecImmune
# Submitted by 02_submit.sh: one array per gene class (GENE env var), one task per sample.
set -euo pipefail
source "${CONFIG:?CONFIG not set, submit via 02_submit.sh}"
: "${GENE:?GENE not set}"
THREADS=${SLURM_CPUS_PER_TASK:-4}

module load miniconda3/26.1.1
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "${CONDA_ENV}"
# env's blast 2.5.0 cannot load libnsl.so.1 -> use blast from ${BLAST_ENV} (first on PATH)
BLAST_BIN=$(conda run -n "${BLAST_ENV}" bash -c 'dirname $(command -v blastn)')
export PATH="${BLAST_BIN}:${PATH}"
blastn -version > /dev/null || { echo "ERROR: blastn not working"; exit 1; }

LINE=$(grep -v '^#' "${SAMPLE_SHEET}" | grep -v '^\s*$' | sed -n "${SLURM_ARRAY_TASK_ID}p")
SAMPLE=$(echo "${LINE}" | cut -f1)
BAM=$(echo "${LINE}" | cut -f2)
[ -n "${SAMPLE}" ] && [ -f "${BAM}" ] || { echo "Bad sample line: '${LINE}'"; exit 1; }
echo "[$(date)] ${GENE} sample=${SAMPLE} host=$(hostname) cpus=${THREADS}"

case "${GENE}" in
    HLA|KIR) DONE="${OUTDIR}/${GENE}/${SAMPLE}/${SAMPLE}.${GENE}.final.type.result.formatted.txt" ;;
    CYP)     DONE="${OUTDIR}/${GENE}/${SAMPLE}/${SAMPLE}.CYP.merge.type.result.txt" ;;
    IG_TR)   DONE="${OUTDIR}/${GENE}/${SAMPLE}/${SAMPLE}.IG_TR_typing_result.txt" ;;
    *) echo "Unknown gene class ${GENE}"; exit 1 ;;
esac
if [ -s "${DONE}" ]; then echo "[skip] already done"; exit 0; fi

REF_ARG=""
if [[ "${GENE}" == CYP || "${GENE}" == IG_TR ]]; then
    REF_ARG="--hg38 ${HG38}"
    # never let SpecImmune build the hg38 index itself (parallel tasks would overwrite each other)
    for e in fai bwt sa; do
        [ -s "${HG38}.${e}" ] || { echo "ERROR: ${HG38}.${e} missing, run 00c_prepare_refs.sbatch hg38 first"; exit 1; }
    done
fi
NCYP=$(grep -c '^>' "${DB}/CYP/CYP.full.fasta" 2>/dev/null || true)
if [ "${GENE}" == CYP ] && [ "${NCYP:-0}" -le 1 ]; then
    echo "ERROR: CYP db is empty, run 00c_prepare_refs.sbatch cyp first"; exit 1
fi

# 1) extract region reads (primary alignments + unmapped) -> fastq.gz
FQ="${READDIR}/${GENE}/${SAMPLE}.${GENE}.fastq.gz"
if [ ! -s "${FQ}" ]; then
    mkdir -p "${READDIR}/${GENE}"
    UNMAP=""; [ "${INCLUDE_UNMAPPED}" = yes ] && UNMAP="*"
    samtools view -@ "${THREADS}" -u -F 0x900 "${BAM}" ${REGIONS[$GENE]} ${UNMAP:+"$UNMAP"} \
        | samtools fastq -@ "${THREADS}" -0 /dev/stdout - 2>/dev/null \
        | gzip -1 > "${FQ}.part"
    mv "${FQ}.part" "${FQ}"
fi
echo "[$(date)] $(( $(zcat "${FQ}" | wc -l) / 4 )) reads extracted"

# 2) SpecImmune typing
mkdir -p "${OUTDIR}/${GENE}"
python3 "${SPECIMMUNE}/scripts/main.py" \
    -r "${FQ}" -n "${SAMPLE}" -o "${OUTDIR}/${GENE}" \
    -i "${GENE}" -y "${READ_TYPE}" -j "${THREADS}" \
    --db "${DB}" ${REF_ARG} ${EXTRA_ARGS}
# main.py exits 0 even when a sub-step fails -> fail the task if the final result is missing
if [ ! -s "${DONE}" ]; then echo "ERROR: ${DONE} not produced; see .err" >&2; exit 1; fi
echo "[$(date)] done"
