#!/usr/bin/env bash
# setup.sh: prepare a project folder for the IWGC annotation pipeline v3 on any
# Linux machine (workstation, server or SLURM cluster).
#
# Needs: Linux, conda (Miniforge/Miniconda/Anaconda), Singularity or Apptainer,
# git, wget or curl, internet access for the downloads.
#
# Example (one workstation, BRAKER4 with RNA-seq, Helixer and UTRs):
#   ./setup.sh --project /data/AmaPa_v3 --species AmaPa \
#       --genome genome.fa --proteins relative_proteins.fa \
#       --rnaseq-dir /data/rnaseq_trimmed --helixer --utrs \
#       --busco-lineage eudicots_odb10 --iwgc-db /path/to/IWGC_functional_databases
#   cd /data/AmaPa_v3/structural && ./run.sh      # then functional/ the same way
#
# Run ./setup.sh --help for every option. Running it again on the same project
# skips what is already there (images, databases, conda environments).
set -euo pipefail
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

usage() { sed -n '/^# OPTIONS/,/^# END/p' "$0" | sed 's/^# \{0,1\}//; /^OPTIONS$/d; /^END$/d'; exit "${1:-0}"; }
# OPTIONS
#  Required
#   --project DIR            project folder; structural/ and functional/ are made inside
#   --species CODE           species code, prefix of every gene ID (e.g. AmaPa)
#  Inputs (copied, or hard-linked when on the same file system, into inputs/)
#   --genome FILE            unmasked genome FASTA, simple headers
#   --proteins FILE [...]    protein FASTA of close relatives (OrthoDB Viridiplantae is added)
#   --rnaseq-dir DIR         trimmed paired-end RNA-seq, <lib>_R1.fq.gz / <lib>_R2.fq.gz
#                            (pattern: --rnaseq-r1 / --rnaseq-r2); selects predictor braker4
#   --isoseq FILE            Iso-Seq / PacBio FLNC reads (.bam, .fa, .fq, optionally .gz)
#   --softmasked-genome FILE already soft-masked genome: skips EDTA
#  Annotation
#   --predictor braker3|braker4   default: braker4 with --rnaseq-dir, else braker3
#   --helixer                add Helixer genes at loci BRAKER missed
#   --utrs                   add 5'/3' UTRs (BRAKER4 transcripts, then Helixer)
#   --ncrna                  also write <SP>.v3.with_ncRNA.gff3: + tRNA, rRNA, Rfam ncRNA genes
#                            (BRAKER4 run_ncrna tools; downloads Rfam, ~400 MB)
#   --lncrna                 with --ncrna: + FEELnc lncRNAs (transcripts: StringTie on --isoseq)
#   --busco-lineage NAME     BUSCO lineage (default: embryophyta_odb10; *_odb12 uses BUSCO 6)
#   --orthodb-version 11|12  OrthoDB Viridiplantae release to download (default: 12)
#  Functional databases
#   --signalp-targetp DIR    folder with SignalP 5.0b and TargetP 2.0 for Linux (folders
#                            signalp-5.0b/ targetp-2.0/ or their .tar.gz; DTU licence)
#   --iwgc-db DIR            folder with current/GenomesDatabase.v1.fixed.prot and
#                            herb_res_prots/total_KO_labeled.fasta (not public; ask the lab)
#   --databases-from DIR     reuse a complete functional databases/ folder (hard links or copy)
#  Machine
#   --executor local|slurm   local: everything on this machine (default);
#                            slurm: every step is its own SLURM job
#   --cores N                local: cores to use (default: all)
#   --slurm-account NAME     slurm: account (sbatch -A)
#   --slurm-partition NAME   slurm: partition for the steps
#   --slurm-gpu-partition NAME   slurm: partition with GPUs for Helixer (else Helixer runs on CPU)
#   --conda-env NAME         conda environment for Snakemake (default: iwgc)
#   --images-from DIR        reuse .sif images from DIR (symlinked) instead of pulling them
#   --skip-downloads         download nothing; only report what is missing
#   --modules LIST           structural,functional (default: both)
# END

# ------------------------------------------------------------------ options
PROJECT=""; SP=""; GENOME=""; PROTEINS=(); RNASEQ=""; R1="{lib}_R1.fq.gz"; R2="{lib}_R2.fq.gz"
ISOSEQ=""; SOFTMASKED=""; PREDICTOR=""; HELIXER=false; UTRS=false; NCRNA=false; LNCRNA=false; LINEAGE="embryophyta_odb10"
ODB=12; IWGC_DB=""; DB_FROM=""; EXECUTOR=local; CORES=""; ACCOUNT=""; PARTITION=""; GPU_PARTITION=""
ENV_NAME=iwgc; IMAGES_FROM=""; SIGTARP=""; SKIP_DL=false; MODULES="structural,functional"
while [ $# -gt 0 ]; do
  case "$1" in
    --project) PROJECT=$2; shift 2 ;;
    --species) SP=$2; shift 2 ;;
    --genome) GENOME=$2; shift 2 ;;
    --proteins) shift; while [ $# -gt 0 ] && [ "${1#--}" = "$1" ]; do PROTEINS+=("$1"); shift; done ;;
    --rnaseq-dir) RNASEQ=$2; shift 2 ;;
    --rnaseq-r1) R1=$2; shift 2 ;;
    --rnaseq-r2) R2=$2; shift 2 ;;
    --isoseq) ISOSEQ=$2; shift 2 ;;
    --softmasked-genome) SOFTMASKED=$2; shift 2 ;;
    --predictor) PREDICTOR=$2; shift 2 ;;
    --helixer) HELIXER=true; shift ;;
    --utrs) UTRS=true; shift ;;
    --ncrna) NCRNA=true; shift ;;
    --lncrna) NCRNA=true; LNCRNA=true; shift ;;
    --busco-lineage) LINEAGE=$2; shift 2 ;;
    --orthodb-version) ODB=$2; shift 2 ;;
    --iwgc-db) IWGC_DB=$2; shift 2 ;;
    --signalp-targetp) SIGTARP=$(cd "$2" && pwd -P); shift 2 ;;
    --databases-from) DB_FROM=$2; shift 2 ;;
    --executor) EXECUTOR=$2; shift 2 ;;
    --cores) CORES=$2; shift 2 ;;
    --slurm-account) ACCOUNT=$2; shift 2 ;;
    --slurm-partition) PARTITION=$2; shift 2 ;;
    --slurm-gpu-partition) GPU_PARTITION=$2; shift 2 ;;
    --conda-env) ENV_NAME=$2; shift 2 ;;
    --images-from) IMAGES_FROM=$2; shift 2 ;;
    --skip-downloads) SKIP_DL=true; shift ;;
    --modules) MODULES=$2; shift 2 ;;
    -h|--help) usage 0 ;;
    *) echo "unknown option: $1 (see --help)" >&2; exit 1 ;;
  esac
done
[ -n "$PROJECT" ] && [ -n "$SP" ] || { echo "--project and --species are required (see --help)" >&2; exit 1; }
[ "$EXECUTOR" = local ] || [ "$EXECUTOR" = slurm ] || { echo "--executor must be local or slurm" >&2; exit 1; }
[ -n "$PREDICTOR" ] || { [ -n "$RNASEQ" ] && PREDICTOR=braker4 || PREDICTOR=braker3; }
case ",$MODULES," in *,structural,*) DO_S=true ;; *) DO_S=false ;; esac
case ",$MODULES," in *,functional,*) DO_F=true ;; *) DO_F=false ;; esac

say()  { printf '\n== %s\n' "$*"; }
warn() { printf 'WARNING: %s\n' "$*" >&2; MISSING+=("$*"); }
MISSING=()
abspath() { (cd "$(dirname "$1")" && printf '%s/%s\n' "$(pwd -P)" "$(basename "$1")"); }
fetch() {  # fetch URL FILE
  if command -v wget >/dev/null 2>&1; then wget -q --show-progress -O "$2.part" "$1"; else curl -fL -o "$2.part" "$1"; fi
  mv "$2.part" "$2"
}
place() {  # place SRC DEST_DIR: hard link if possible, else copy
  local src; src=$(abspath "$1"); mkdir -p "$2"
  [ -e "$2/$(basename "$src")" ] && return 0
  ln "$src" "$2/" 2>/dev/null || cp "$src" "$2/"
}

# ------------------------------------------------------------------ 1. requirements
say "Checking requirements"
[ "$(uname -s)" = Linux ] || echo "WARNING: this pipeline needs Linux (Singularity/Apptainer); $(uname -s) is not supported" >&2
command -v conda >/dev/null 2>&1 || { echo "ERROR: conda not found. Install Miniforge: https://github.com/conda-forge/miniforge" >&2; exit 1; }
if command -v singularity >/dev/null 2>&1; then SING=singularity
elif command -v apptainer >/dev/null 2>&1; then SING=apptainer
else echo "ERROR: Singularity or Apptainer is required (https://apptainer.org/docs/admin/main/installation.html)" >&2; exit 1; fi
command -v git >/dev/null 2>&1 || { echo "ERROR: git not found" >&2; exit 1; }
command -v wget >/dev/null 2>&1 || command -v curl >/dev/null 2>&1 || { echo "ERROR: wget or curl is required" >&2; exit 1; }
[ "$EXECUTOR" = local ] || command -v sbatch >/dev/null 2>&1 || { echo "ERROR: --executor slurm but sbatch is not on PATH" >&2; exit 1; }
[ -n "$CORES" ] || CORES=$(nproc)
CONDA_BASE=$(conda info --base)
echo "conda: $CONDA_BASE   containers: $SING $($SING --version | awk '{print $NF}')   cores: $CORES   executor: $EXECUTOR"

# ------------------------------------------------------------------ 2. conda environment
say "Conda environment '$ENV_NAME'"
source "$CONDA_BASE/etc/profile.d/conda.sh"
if conda env list | awk '{print $1}' | grep -qx "$ENV_NAME"; then
  echo "exists"
else
  CMD=conda; command -v mamba >/dev/null 2>&1 && CMD=mamba
  $CMD env create -y -n "$ENV_NAME" -f "$REPO/environment.yml"
fi
set +u; conda activate "$ENV_NAME"; set -u
snakemake --version >/dev/null

mkdir -p "$PROJECT"; PROJECT=$(cd "$PROJECT" && pwd -P)
# container caches and temporary files in the project, not in $HOME (often small)
mkdir -p "$PROJECT/tmp/cache"
export SINGULARITY_CACHEDIR=$PROJECT/tmp/cache APPTAINER_CACHEDIR=$PROJECT/tmp/cache
export SINGULARITY_TMPDIR=$PROJECT/tmp APPTAINER_TMPDIR=$PROJECT/tmp TMPDIR=$PROJECT/tmp
CFG() { python3 "$REPO/common/configure.py" "$@"; }
min() { [ "$1" -lt "$2" ] && echo "$1" || echo "$2"; }

# ------------------------------------------------------------------ helpers: images
pull() {  # pull MODULE_DIR FILE URI
  local f="$1/images/$2"
  mkdir -p "$1/images"
  [ -e "$f" ] && return 0
  if [ -n "$IMAGES_FROM" ] && [ -e "$IMAGES_FROM/$2" ]; then ln -s "$(abspath "$IMAGES_FROM/$2")" "$f"; return 0; fi
  if $SKIP_DL; then warn "image missing: $f ($3)"; return 0; fi
  echo "pulling $2 <- $3"
  (cd "$1/images" && $SING pull "$2" "$3") \
    || warn "could not pull $2 from $3"
}
build() {  # build MODULE_DIR FILE RECIPE: build an image from a recipe of this repository
  local f="$1/images/$2"
  mkdir -p "$1/images"
  [ -e "$f" ] && return 0
  if [ -n "$IMAGES_FROM" ] && [ -e "$IMAGES_FROM/$2" ]; then ln -s "$(abspath "$IMAGES_FROM/$2")" "$f"; return 0; fi
  if $SKIP_DL; then warn "image missing: $f (build: $SING build --fakeroot $2 $3)"; return 0; fi
  echo "building $2 from $3"
  (cd "$(dirname "$3")" && { $SING build --fakeroot "$f" "$(basename "$3")" >"$PROJECT/tmp/build_$2.log" 2>&1 \
     || $SING build --fakeroot --ignore-fakeroot-command "$f" "$(basename "$3")" >>"$PROJECT/tmp/build_$2.log" 2>&1; }) \
    || { rm -f "$f"; warn "could not build $2 here (log: $PROJECT/tmp/build_$2.log): build it where '$SING build --fakeroot' works and copy it to $1/images/"; }
}
run_settings() {  # run_settings MODULE_DIR
  cat > "$1/run_settings.sh" <<EOF
# written by setup.sh $(date +%F); read by run.sh
CONDA_BASE="$CONDA_BASE"
CONDA_ENV="$ENV_NAME"
EXECUTOR=$EXECUTOR
CORES=$CORES
EOF
  cp "$REPO/common/run.sh" "$1/run.sh"; chmod +x "$1/run.sh"
  if [ "$EXECUTOR" = slurm ]; then
    cat > "$1/submit_slurm.sh" <<EOF
#!/usr/bin/env bash
# Submit the orchestrator of this module: a small, long job that sends every
# step as its own SLURM job (profiles/slurm/config.yaml).
cd "\$(dirname "\$0")"
sbatch --job-name=$SP-$(basename "$1") ${ACCOUNT:+-A $ACCOUNT} ${PARTITION:+-p $PARTITION} \\
  --time=7-00:00:00 --cpus-per-task=2 --mem=8G --output=%x_%j.out --error=%x_%j.err \\
  --wrap "./run.sh"
EOF
    chmod +x "$1/submit_slurm.sh"
    mkdir -p "$1/profiles/slurm"
    cat > "$1/profiles/slurm/config.yaml" <<EOF
# Snakemake SLURM profile written by setup.sh: every step is its own SLURM job.
executor: slurm
jobs: 10
latency-wait: 120
default-resources:
  slurm_account: "${ACCOUNT}"
  slurm_partition: "${PARTITION}"
  runtime: 4320
  mem_mb: 16000
set-resources:
  busco:
    mem_mb: 64000
  edta:
    mem_mb: 46000
  minimap2:
    mem_mb: 64000
  ncrna_cmscan:
    mem_mb: 48000
  ncrna_feelnc:
    mem_mb: 64000
  mmseqs2:
    mem_mb: 64000
  interproscan:
    mem_mb: 32000
  multiloc:
    mem_mb: 32000
EOF
  fi
}

# ================================================================== STRUCTURAL
if $DO_S; then
  S=$PROJECT/structural
  say "Structural module: $S"
  mkdir -p "$S/inputs" "$S/images" "$PROJECT/tmp"
  cp "$REPO/structural/Snakefile" "$S/"
  rm -rf "$S/scripts" && cp -r "$REPO/structural/scripts" "$S/scripts"
  [ -f "$S/config.yaml" ] || cp "$REPO/structural/config.yaml" "$S/config.yaml"
  BINDS=()
  SET=(volume_name="$S" species_abbreviation="$SP" braker_species="${SP}_v3" predictor="$PREDICTOR"
       edta_threads="$(min 8 "$CORES")" minimap2_threads="$(min 32 "$CORES")" braker_threads="$(min 48 "$CORES")"
       busco_threads="$(min 16 "$CORES")" helixer="$HELIXER" add_utrs="$UTRS"
       ncrna="$NCRNA" ncrna_lncrna="$LNCRNA" ncrna_threads="$(min 16 "$CORES")")

  # inputs
  if [ -n "$GENOME" ]; then place "$GENOME" "$S/inputs"; SET+=(fasta_file="$(basename "$GENOME")"); fi
  if [ -n "$SOFTMASKED" ]; then place "$SOFTMASKED" "$S/inputs"; SET+=(softmasked_genome="$(basename "$SOFTMASKED")"); fi
  PF=()
  for p in "${PROTEINS[@]+"${PROTEINS[@]}"}"; do place "$p" "$S/inputs"; PF+=("$(basename "$p")"); done
  ODB_FA=Viridiplantae.odb$ODB.fa
  if [ ! -s "$S/inputs/$ODB_FA" ]; then
    if $SKIP_DL; then warn "OrthoDB Viridiplantae missing: $S/inputs/$ODB_FA"
    else echo "downloading OrthoDB v$ODB Viridiplantae"
      fetch "https://bioinf.uni-greifswald.de/bioinf/partitioned_odb$ODB/Viridiplantae.fa.gz" "$S/inputs/$ODB_FA.gz"
      gunzip -f "$S/inputs/$ODB_FA.gz"; fi
  fi
  PF+=("$ODB_FA")
  SET+=("protein_files=[$(IFS=,; echo "${PF[*]}")]")
  if [ -n "$ISOSEQ" ]; then place "$ISOSEQ" "$S/inputs"; SET+=(isoseq_reads="$(basename "$ISOSEQ")"); else SET+=(isoseq_reads=); fi
  if [ -n "$RNASEQ" ]; then
    RNASEQ=$(cd "$RNASEQ" && pwd -P); BINDS+=("$RNASEQ")
    SET+=(rnaseq_dir="$RNASEQ" rnaseq_r1="$R1" rnaseq_r2="$R2")
  fi

  # BUSCO lineage + image
  if [[ "$LINEAGE" == *_odb12 ]]; then BIMG=busco_v6.1.0.sif; BURI=docker://ezlabgva/busco:v6.1.0_cv2
  else BIMG=busco.sif; BURI=docker://ezlabgva/busco:v5.8.2_cv1; fi
  SET+=(busco_lineage="busco_downloads/lineages/$LINEAGE" busco_image="images/$BIMG")

  # images
  pull "$S" "$BIMG" "$BURI"
  pull "$S" samtools.sif docker://staphb/samtools:1.19
  pull "$S" gffread.sif docker://quay.io/biocontainers/gffread:0.12.7--h077b44d_6
  if [ "$PREDICTOR" = braker3 ]; then
    if [ -n "$ISOSEQ" ]; then pull "$S" braker3_isoseq.sif docker://teambraker/braker3:isoseq; else pull "$S" braker3.sif docker://teambraker/braker3:latest; fi
  else
    pull "$S" braker3.sif docker://teambraker/braker3:v3.1.1   # TSEBRA (Helixer) and UTR steps
  fi
  [ -n "$ISOSEQ" ] && pull "$S" minimap2.sif docker://staphb/minimap2:2.26
  if [ -z "$SOFTMASKED" ]; then
    pull "$S" bedtools.sif docker://quay.io/biocontainers/bedtools:2.31.1--h13024bc_3
    build "$S" EDTA.sif "$REPO/structural/containers/EDTA_1.9.6.def"
  fi
  if $HELIXER; then
    pull "$S" helixer.sif docker://gglyptodon/helixer-docker:helixer_v0.3.7_cuda_12.2.2-cudnn8_1
    if [ ! -d "$S/helixer_models/land_plant" ] && ! $SKIP_DL && [ -e "$S/images/helixer.sif" ]; then
      echo "downloading the Helixer land_plant model"
      mkdir -p "$S/helixer_models"
      $SING exec -B "$S" "$S/images/helixer.sif" fetch_helixer_models.py --lineage land_plant --custom-path "$S/helixer_models" \
        || warn "could not download the Helixer model (Helixer will try again at run time)"
    fi
    [ -d "$S/helixer_models/land_plant" ] && SET+=(helixer_model_dir="$S/helixer_models")
    if [ "$EXECUTOR" = slurm ] && [ -n "$GPU_PARTITION" ]; then SET+=(helixer_gpu=true helixer_partition="$GPU_PARTITION")
    else SET+=(helixer_gpu=false); fi
    SET+=(helixer_threads="$(min 8 "$CORES")")
  fi

  # ncRNA: BRAKER4 run_ncrna images + Rfam (Rfam.cm indexed with cmpress)
  if $NCRNA; then
    pull "$S" trnascan-se.sif docker://quay.io/biocontainers/trnascan-se:2.0.12--pl5321h031d066_0
    pull "$S" pybarrnap.sif docker://quay.io/biocontainers/pybarrnap:0.5.1--pyhdfd78af_0
    pull "$S" infernal.sif docker://quay.io/biocontainers/infernal:1.1.5--pl5321h031d066_2
    if $LNCRNA; then
      pull "$S" feelnc.sif docker://quay.io/biocontainers/feelnc:0.2--pl526_0
      pull "$S" stringtie.sif docker://quay.io/biocontainers/stringtie:3.0.3--h29c0135_0
      [ -n "$ISOSEQ" ] || warn "--lncrna without --isoseq: set ncrna_transcripts (a transcript GTF in inputs/) in config.yaml"
    fi
    RF=$S/rfam
    if [ ! -s "$RF/Rfam.cm.i1m" ]; then
      if $SKIP_DL; then warn "Rfam missing: $RF (Rfam.cm, Rfam.clanin, family.txt from https://ftp.ebi.ac.uk/pub/databases/Rfam/CURRENT/)"
      else
        mkdir -p "$RF"; U=https://ftp.ebi.ac.uk/pub/databases/Rfam/CURRENT
        echo "downloading Rfam"
        [ -s "$RF/Rfam.cm" ] || { fetch "$U/Rfam.cm.gz" "$RF/Rfam.cm.gz" && gunzip -f "$RF/Rfam.cm.gz"; }
        [ -s "$RF/Rfam.clanin" ] || fetch "$U/Rfam.clanin" "$RF/Rfam.clanin"
        [ -s "$RF/family.txt" ] || { fetch "$U/database_files/family.txt.gz" "$RF/family.txt.gz" && gunzip -f "$RF/family.txt.gz"; }
        [ -e "$S/images/infernal.sif" ] && $SING exec -B "$S" "$S/images/infernal.sif" cmpress -F "$RF/Rfam.cm" >/dev/null \
          || warn "could not index Rfam.cm (cmpress); the ncrna_cmscan step will do it"
      fi
    fi
    SET+=(rfam_dir="rfam")
  fi

  # BUSCO lineage files
  if [ ! -d "$S/busco_downloads/lineages/$LINEAGE" ]; then
    if $SKIP_DL || [ ! -e "$S/images/$BIMG" ]; then warn "BUSCO lineage missing: $S/busco_downloads/lineages/$LINEAGE"
    else (cd "$S" && $SING exec -B "$S" "images/$BIMG" busco --download "$LINEAGE" >/dev/null) || warn "could not download BUSCO lineage $LINEAGE"; fi
  fi

  # BRAKER4 workflow: own clone + Snakemake 8 environment + profile
  if [ "$PREDICTOR" = braker4 ]; then
    T=$PROJECT/tools; B4=$T/BRAKER4; B4ENV=$T/envs/braker4
    mkdir -p "$T"
    if [ ! -d "$B4" ]; then git clone -q https://github.com/Gaius-Augustus/BRAKER4.git "$B4" && git -C "$B4" checkout -q 6a5ee16591a0a15872aa838d9dee68e54f614ee0; fi
    if [ ! -x "$B4ENV/bin/snakemake" ]; then
      conda create -y -q -p "$B4ENV" -c conda-forge python=3.11 pip >/dev/null
      PYTHONNOUSERSITE=1 PIP_CONFIG_FILE=/dev/null PIP_KEYRING_PROVIDER=disabled \
        "$B4ENV/bin/pip" install -q snakemake==8.18.2 snakemake-executor-plugin-slurm==2.6.0 pandas
    fi
    cat > "$T/braker4_env.sh" <<EOF
# BRAKER4's Snakemake 8 (sourced by the structural braker rule)
export PATH="$B4ENV/bin:\$PATH" PYTHONNOUSERSITE=1
export SINGULARITY_CACHEDIR="$PROJECT/tmp" APPTAINER_CACHEDIR="$PROJECT/tmp"
EOF
    mkdir -p "$T/braker4_profile" "$T/singularity_images"
    B4BINDS="-B $PROJECT$(for b in "${BINDS[@]+"${BINDS[@]}"}"; do printf ' -B %s' "$b"; done)"
    if [ "$EXECUTOR" = slurm ]; then
      cat > "$T/braker4_profile/config.yaml" <<EOF
executor: slurm
jobs: 20
max-threads: $(min 48 "$CORES")
use-singularity: true
singularity-prefix: $T/singularity_images
singularity-args: '$B4BINDS --env "PREPEND_PATH=/opt/conda/bin"'
rerun-triggers: mtime
latency-wait: 120
default-resources:
  slurm_account: "$ACCOUNT"
  slurm_partition: "$PARTITION"
  tmpdir: "'$PROJECT/tmp'"
EOF
    else
      cat > "$T/braker4_profile/config.yaml" <<EOF
cores: $CORES
use-singularity: true
singularity-prefix: $T/singularity_images
singularity-args: '$B4BINDS --env "PREPEND_PATH=/opt/conda/bin"'
rerun-triggers: mtime
default-resources:
  tmpdir: "'$PROJECT/tmp'"
EOF
    fi
    MEM_MB=$(awk '/MemTotal/ { printf "%d", $2 / 1024 * 0.9 }' /proc/meminfo)
    SET+=(braker4_dir="$B4" braker4_env="$T/braker4_env.sh" braker4_profile="$T/braker4_profile")
    [ "$EXECUTOR" = local ] && SET+=("braker4_config={SLURM_ARGS: {mem_of_node: $MEM_MB}}")
  fi
  SET+=("extra_binds=[$(IFS=,; echo "${BINDS[*]+"${BINDS[*]}"}")]")
  CFG "$S/config.yaml" "${SET[@]}"
  run_settings "$S"
fi

# ================================================================== FUNCTIONAL
if $DO_F; then
  F=$PROJECT/functional
  say "Functional module: $F"
  mkdir -p "$F/inputs" "$F/images" "$F/databases" "$PROJECT/tmp"
  cp "$REPO/functional/Snakefile" "$F/"
  rm -rf "$F/scripts" && cp -r "$REPO/functional/scripts" "$F/scripts"
  [ -f "$F/config.yaml" ] || cp "$REPO/functional/config.yaml" "$F/config.yaml"
  SET=(volume_name="$F" species_name="$SP" final_filtering_gff="$SP.v3.gff3"
       mmseqs_threads="$(min 20 "$CORES")" interproscan_threads="$(min 30 "$CORES")"
       multiloc_jobs="$(min 20 "$CORES")")
  if [ -n "$GENOME" ]; then place "$GENOME" "$F/inputs"; SET+=(fasta_file="$(basename "$GENOME")"); fi

  pull "$F" agat.sif     docker://quay.io/biocontainers/agat:1.4.0--pl5321hdfd78af_0
  pull "$F" gffread.sif  docker://quay.io/biocontainers/gffread:0.12.7--h077b44d_6
  pull "$F" mmseqs2.sif  docker://quay.io/biocontainers/mmseqs2:13.45111--h95f258a_1
  pull "$F" iprscan.sif  docker://interpro/interproscan:5.77-108.0
  pull "$F" hmmer3.sif   docker://quay.io/biocontainers/hmmer:3.3--he1b5a44_0
  pull "$F" samtools.sif docker://quay.io/biocontainers/samtools:1.19.2--h50ea8bc_1
  build "$F" multiloc2_v3.img "$REPO/functional/containers/multiloc2.def"
  # SignalP 5 / TargetP 2 (DTU licence: not redistributable): built from the user's copies
  if [ ! -e "$F/images/sigtarp.sif" ] && [ -z "$IMAGES_FROM$SIGTARP" ]; then
    warn "image missing: $F/images/sigtarp.sif: download SignalP 5.0b and TargetP 2.0 (Linux) from https://services.healthtech.dtu.dk/ and give --signalp-targetp DIR"
  elif [ ! -e "$F/images/sigtarp.sif" ] && [ -n "$SIGTARP" ]; then
    B=$PROJECT/tmp/sigtarp_build; rm -rf "$B"; mkdir -p "$B/external"
    for t in signalp-5.0b targetp-2.0; do
      if [ -d "$SIGTARP/$t" ]; then cp -r "$SIGTARP/$t" "$B/external/"
      elif ls "$SIGTARP"/$t*.tar.gz >/dev/null 2>&1; then tar -xzf "$(ls "$SIGTARP"/$t*.tar.gz | head -1)" -C "$B/external"
      else warn "$t not found in $SIGTARP (folder $t/ or $t*.tar.gz)"; fi
    done
    cp "$REPO/functional/containers/sigtarp.def" "$B/"
    build "$F" sigtarp.sif "$B/sigtarp.def"
  else
    build "$F" sigtarp.sif "$REPO/functional/containers/sigtarp.def"
  fi

  D=$F/databases
  if [ -n "$DB_FROM" ]; then
    for x in current herb_res_prots mmseqs_db interproscan-5.77-108.0 Pfam-A.hmm Pfam-A.hmm.h3f Pfam-A.hmm.h3i Pfam-A.hmm.h3m Pfam-A.hmm.h3p; do
      [ -e "$D/$x" ] || [ ! -e "$DB_FROM/$x" ] || cp -al "$DB_FROM/$x" "$D/" 2>/dev/null || cp -r "$DB_FROM/$x" "$D/"
    done
  fi
  if [ -n "$IWGC_DB" ]; then
    place "$IWGC_DB/current/GenomesDatabase.v1.fixed.prot" "$D/current"
    place "$IWGC_DB/herb_res_prots/total_KO_labeled.fasta" "$D/herb_res_prots"
  fi
  [ -s "$D/current/GenomesDatabase.v1.fixed.prot" ] || warn "IWGC NCBI database missing: $D/current/GenomesDatabase.v1.fixed.prot (give --iwgc-db)"
  [ -s "$D/herb_res_prots/total_KO_labeled.fasta" ] || warn "herbicide-resistance database missing: $D/herb_res_prots/total_KO_labeled.fasta (give --iwgc-db)"
  if [ ! -s "$D/mmseqs_db/uniref50.dbtype" ] && [ ! -s "$D/mmseqs_db/uniref50" ]; then
    if $SKIP_DL || [ ! -e "$F/images/mmseqs2.sif" ]; then warn "UniRef50 missing: $D/mmseqs_db/uniref50"
    else echo "downloading UniRef50 (MMseqs2 database; large, takes hours)"; mkdir -p "$D/mmseqs_db"
      $SING exec -B "$F" "$F/images/mmseqs2.sif" mmseqs databases UniRef50 "$D/mmseqs_db/uniref50" "$PROJECT/tmp/mmseqs_dl" --threads "$CORES" \
        || warn "UniRef50 download failed"; rm -rf "$PROJECT/tmp/mmseqs_dl"; fi
  fi
  if [ ! -s "$D/Pfam-A.hmm.h3m" ]; then
    if $SKIP_DL || [ ! -e "$F/images/hmmer3.sif" ]; then warn "Pfam-A missing: $D/Pfam-A.hmm"
    else echo "downloading Pfam-A"
      fetch https://ftp.ebi.ac.uk/pub/databases/Pfam/current_release/Pfam-A.hmm.gz "$D/Pfam-A.hmm.gz" && gunzip -f "$D/Pfam-A.hmm.gz" \
        && $SING exec -B "$F" "$F/images/hmmer3.sif" hmmpress -f "$D/Pfam-A.hmm" >/dev/null || warn "Pfam-A download/hmmpress failed"; fi
  fi
  IPR=interproscan-5.77-108.0
  if [ ! -d "$D/$IPR/data" ]; then
    if $SKIP_DL; then warn "InterProScan data missing: $D/$IPR/data"
    else echo "downloading InterProScan 5.77-108.0 data (large)"
      fetch "https://ftp.ebi.ac.uk/pub/software/unix/iprscan/5/5.77-108.0/$IPR-64-bit.tar.gz" "$PROJECT/tmp/$IPR.tar.gz" \
        && tar -xzf "$PROJECT/tmp/$IPR.tar.gz" -C "$D" && rm -f "$PROJECT/tmp/$IPR.tar.gz" \
        && (cd "$D/$IPR" && $SING exec -B "$D/$IPR/data:/opt/interproscan/data" "$F/images/iprscan.sif" \
              bash -c "cd /opt/interproscan && python3 setup.py -f interproscan.properties") \
        || warn "InterProScan data download/indexing failed"
    fi
  fi
  CFG "$F/config.yaml" "${SET[@]}"
  run_settings "$F"
fi

# ------------------------------------------------------------------ summary
say "Dry run"
for m in structural functional; do
  [ -d "$PROJECT/$m" ] || continue
  if (cd "$PROJECT/$m" && ./run.sh -n --quiet >"$PROJECT/tmp/dryrun_$m.log" 2>&1); then echo "$m: OK"
  elif [ $m = functional ] && [ ! -e "$PROJECT/functional/inputs/$SP.v3.gff3" ] \
       && grep -q "inputs/$SP.v3.gff3" "$PROJECT/tmp/dryrun_$m.log"; then
    echo "functional: OK (waits for structural/final_outputs/$SP.v3.gff3)"
  else echo "$m: not ready yet, see $PROJECT/tmp/dryrun_$m.log (last lines below)"; tail -5 "$PROJECT/tmp/dryrun_$m.log"; fi
done
if [ ${#MISSING[@]} -gt 0 ]; then
  say "Still missing"; printf ' - %s\n' "${MISSING[@]}"
fi
say "Next"
for m in structural functional; do
  [ -d "$PROJECT/$m" ] || continue
  if [ "$EXECUTOR" = slurm ]; then echo "cd $PROJECT/$m && ./submit_slurm.sh"; else echo "cd $PROJECT/$m && ./run.sh"; fi
done
echo "(functional after structural: it takes structural/final_outputs/$SP.v3.gff3 by itself)"
