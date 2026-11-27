#!/bin/bash
# Submit everything at once on Nano4:
#   [prep refs if needed] -> one array per gene class (HLA/KIR/CYP/IG_TR, each on its own queue) -> summary
# Usage: bash 02_submit.sh              # all samples, all GENE_CLASSES
#        bash 02_submit.sh 1            # test: sample #1 only
#        bash 02_submit.sh 5,17 "HLA"   # subset of samples / classes
set -euo pipefail
DIR=$(cd "$(dirname "$0")" && pwd)
export CONFIG=${DIR}/config.sh
source "${CONFIG}"
mkdir -p "${LOGDIR}" "${OUTDIR}"

N=$(grep -v '^#' "${SAMPLE_SHEET}" | grep -vc '^\s*$')
ARRAY=${1:-1-${N}}
CLASSES=${2:-${GENE_CLASSES}}
COMMON=(-A "${SLURM_ACCOUNT}" --parsable --export=ALL,CONFIG="${CONFIG}")
echo "Samples in sheet: ${N}   array: ${ARRAY}   classes: ${CLASSES}"

# CYP needs PharmVar FASTA: stop here rather than submit jobs that cannot work
NCYP=$(grep -c '^>' "${DB}/CYP/CYP.full.fasta" 2>/dev/null || true)
if [[ " ${CLASSES} " == *" CYP "* ]] && [ "${NCYP:-0}" -le 1 ] \
   && [ -z "$(find "${PHARMVAR_DIR}" -type f \( -name '*.fasta' -o -name '*.fa' \) -print -quit)" ]; then
    echo "ERROR: CYP db empty and no FASTA under ${PHARMVAR_DIR}. Add PharmVar FASTA or drop CYP from classes."; exit 1
fi

# Prep jobs, only if missing: hg38 + bwa index (CYP, IG_TR wait) and CYP db (CYP waits)
DEP_HG38=""; DEP_CYP=""
if [[ " ${CLASSES} " =~ \ (CYP|IG_TR)\  ]] && { [ ! -s "${HG38}.fai" ] || [ ! -s "${HG38}.sa" ]; }; then
    P=$(sbatch "${COMMON[@]}" -J SI_prep_hg38 -o "${LOGDIR}/prep_hg38.%j.out" -e "${LOGDIR}/prep_hg38.%j.err" "${DIR}/00c_prepare_refs.sbatch" hg38)
    DEP_HG38=":${P}"; echo "prep hg38        job ${P}  (bwa index, ~1 h; CYP/IG_TR wait for it)"
fi
if [[ " ${CLASSES} " == *" CYP "* ]] && [ "${NCYP:-0}" -le 1 ]; then
    P=$(sbatch "${COMMON[@]}" -J SI_prep_cyp -o "${LOGDIR}/prep_cyp.%j.out" -e "${LOGDIR}/prep_cyp.%j.err" "${DIR}/00c_prepare_refs.sbatch" cyp)
    DEP_CYP=":${P}"; echo "prep CYP db      job ${P}  (CYP waits for it)"
fi

JOBS=()
for G in ${CLASSES}; do
    case "${G}" in
        CYP)   A="${DEP_HG38}${DEP_CYP}" ;;
        IG_TR) A="${DEP_HG38}" ;;
        *)     A="" ;;
    esac
    D=""; [ -n "${A}" ] && D="--dependency=afterok${A}"
    J=$(sbatch "${COMMON[@]}" ${D} -J "SI_${G}" \
        -p "${PART[$G]}" -c "${CPUS[$G]}" --mem="${MEM[$G]}" \
        --array="${ARRAY}%${MAXC[$G]}" \
        --export=ALL,CONFIG="${CONFIG}",GENE="${G}" \
        -o "${LOGDIR}/${G}.%A_%a.out" -e "${LOGDIR}/${G}.%A_%a.err" \
        "${DIR}/01_run_specimmune.sbatch")
    JOBS+=("${J}")
    printf "%-6s array    job %s  (%s, %s cores, %s, max %s running)\n" "${G}" "${J}" "${PART[$G]}" "${CPUS[$G]}" "${MEM[$G]}" "${MAXC[$G]}"
done

# Summary after all arrays finish (even if some tasks fail)
S=$(sbatch -A "${SLURM_ACCOUNT}" --parsable -J SI_summary -p ngs8g -c 1 --mem=8G \
      --dependency=afterany:$(IFS=:; echo "${JOBS[*]}") \
      -o "${LOGDIR}/summary.%j.out" -e "${LOGDIR}/summary.%j.err" \
      --wrap "module load miniconda3/26.1.1; source \$(conda info --base)/etc/profile.d/conda.sh; conda activate ${CONDA_ENV}; python3 ${DIR}/03_collect_results.py ${OUTDIR}")
echo "summary          job ${S}  (ngs8g, runs after all arrays)"
echo "Monitor: squeue -u \$USER ;  logs in ${LOGDIR}"
