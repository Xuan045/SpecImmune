# ===== SpecImmune pipeline config (edit here) =====
PROJECT=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)  # <repo>/twb_pipeline (ROOT/pipeline is a symlink to it)
SPECIMMUNE=$(dirname "${PROJECT}")                         # SpecImmune repo (fork)
ROOT=$(dirname "${SPECIMMUNE}")                            # project root: resources/, results/, logs/ ...
DB=${ROOT}/resources/db
CONDA_ENV=SpecImmune
BLAST_ENV=SpecImmune_blast   # blast 2.17; the env's own blast 2.5.0 needs libnsl.so.1, which is missing

# TWB LRS data (PacBio HiFi, GRCh38 no-alt, haplotagged BAM per sample)
# site-specific values (LRS_DIR, SLURM_ACCOUNT) live in config.local.sh, which is not in git
# (copy config.local.sh.example)
LRS_DIR=""
SLURM_ACCOUNT=""
SAMPLE_SHEET=${PROJECT}/samples.tsv
OUTDIR=${ROOT}/results
READDIR=${ROOT}/extracted_reads
LOGDIR=${ROOT}/logs

READ_TYPE=pacbio-hifi
GENE_CLASSES="HLA KIR CYP IG_TR"
HG38=${ROOT}/resources/ref/hg38_no_alt.fa        # made by 00c_prepare_refs.sbatch (zenodo 14722796)
PHARMVAR_DIR=${ROOT}/resources/pharmvar-6.2.29   # PharmVar 6.2.29 incl. *.haplotypes.fasta (repo copy pharmvar-6.2 has no FASTA)
EXTRA_ARGS=""   # e.g. "--drug_recommendation True"

# ---- Nano4 resources per gene class (queue rule: 8G per core, see man.twcc.ai) ----
#          partition  cores  mem   max_concurrent(array throttle)
declare -A PART=( [HLA]=ngs62g [KIR]=ngs32g [CYP]=ngs32g [IG_TR]=ngs62g )
declare -A CPUS=( [HLA]=8      [KIR]=4      [CYP]=4      [IG_TR]=8      )
declare -A MEM=(  [HLA]=62G    [KIR]=32G    [CYP]=32G    [IG_TR]=62G    )
# per-user job caps: ngs62g=120, ngs32g=250  ->  60+60 on ngs62g, 120+120 on ngs32g
declare -A MAXC=( [HLA]=60     [KIR]=120    [CYP]=120    [IG_TR]=60     )
[ -f "${PROJECT}/config.local.sh" ] && source "${PROJECT}/config.local.sh"

# GRCh38 regions (primary contigs from SpecImmune ExtractReads.sh; BAM is no-alt)
declare -A REGIONS
REGIONS[HLA]="chr6:29700000-33200000"
REGIONS[KIR]="chr19:53600000-56300000"
REGIONS[CYP]="chr13:48037726-48052755 chr8:18386301-18401218 chr12:21131194-21239796 chr19:40800000-41220000 chr10:93000000-95100000 chr11:14837440-14952231 chr15:51178057-51368601 chr15:74689542-74755536 chr19:15858023-15918077 chr1:46727838-46849413 chr1:47107435-47179735 chr1:59873308-59946773 chr22:42106499-42150865 chr2:38046973-38129902 chr7:963181-1009640 chr7:99600000-99976102 chr7:99235817-99287619 chr20:49483874-49588137"
REGIONS[IG_TR]="chr14:104000000-107349540 chr22:22000000-25340000 chr22:16900000-17000000 chr14:21000000-23000000 chr7:142200000-143000000 chr2:88800000-92100000 chr2:97000000-97400000 chr16:28100000-34600000 chr7:38200000-38400000 chr15:19000000-23000000 chr9:33600000-33800000 chr2:94265000-94266000 chr2:94953000-94954000 chr21:10649000-10650000 chr22:10685500-10686000 chr8:47202000-47203000 chrY:11473700-11474100"
INCLUDE_UNMAPPED=yes
