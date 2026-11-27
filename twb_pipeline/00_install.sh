#!/bin/bash
# One-time: install SpecImmune + build databases. Run on a login node (or as an sbatch job).
set -euo pipefail
source "$(dirname "$0")/config.sh"
module load miniconda3/26.1.1

if [ ! -f "${SPECIMMUNE}/scripts/main.py" ]; then
    # TWB fork (upstream: deepomicslab/SpecImmune); twb_pipeline/ lives inside it
    git clone -b twb-main https://github.com/Xuan045/SpecImmune.git "${SPECIMMUNE}"
fi
cd "${SPECIMMUNE}"

if ! conda env list | awk '{print $1}' | grep -qx "${CONDA_ENV}"; then
    conda env create -n "${CONDA_ENV}" -f environment.yml
fi
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "${CONDA_ENV}"
pip install --no-deps dysgu==1.6.2
chmod +x -R bin/*

for g in HLA KIR IG_TR; do
    echo "[make_db] ${g}"
    python scripts/make_db.py -o "${DB}" -i "${g}"
done

# env's blast 2.5.0 needs libnsl.so.1 (missing) -> separate env with a working BLAST, then build BLAST dbs
conda env list | awk '{print $1}' | grep -qx "${BLAST_ENV}" \
    || conda create -y -n "${BLAST_ENV}" -c bioconda -c conda-forge "blast>=2.15"
bash "$(dirname "$0")/00d_build_blastdb.sh" HLA KIR IG_TR

# CYP: download PharmVar (https://www.pharmvar.org/download) manually, unzip, then:
#   find pharmvar-* -type f -name "*.fasta" -exec cat {} + > CYP.all.fasta
#   python scripts/make_db.py -o "${DB}" -i CYP --CYP_fa CYP.all.fasta
echo "Install done. DB at ${DB}"
