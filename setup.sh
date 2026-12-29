#!/usr/bin/env bash
# setup.sh: prepare the IWGC annotation pipeline v3 on any Linux machine
# (workstation, server or SLURM cluster).
#
# Needs: Linux, conda (Miniforge/Miniconda/Anaconda), Singularity or Apptainer,
# git, wget or curl, internet access for the downloads.
#
# Usual use: clone the repository, put the inputs in their folders, run setup.sh
#   structural/inputs/genome/      the genome FASTA (one file)
#   structural/inputs/proteins/    proteins of close relatives (OrthoDB is added)
#   structural/inputs/rnaseq/      trimmed RNA-seq pairs <lib>_R1/_R2.fq.gz -> BRAKER4
#   structural/inputs/isoseq/      Iso-Seq FLNC reads (one file)
#   structural/inputs/softmasked/  optional: a soft-masked genome (EDTA is skipped)
#   structural/config.yaml         species_abbreviation and the options
#                                  (helixer, add_utrs, ncrna, ...); paths there,
#                                  absolute or in inputs/, are used instead of the folders
#   functional/databases/          the two IWGC databases (current/, herb_res_prots/)
#
#   ./setup.sh            find the inputs, show them, ask, then download what is missing
#   ./setup.sh --check    only find and show the inputs
#   ./setup.sh --submit   the same as ./setup.sh, but the downloads run as a SLURM job
# Every option below overrides what is found. Run ./setup.sh --help for all of
# them. Running it again skips what is already there.
set -euo pipefail
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

usage() { sed -n '/^# OPTIONS/,/^# END/p' "$0" | sed 's/^# \{0,1\}//; /^OPTIONS$/d; /^END$/d'; exit "${1:-0}"; }
# OPTIONS
#  Project
#   --project DIR            project folder (default: this repository); with another
#                            folder, structural/ and functional/ are made inside it
#   --species CODE           species code, prefix of every gene ID (e.g. AmaPa);
#                            default: species_abbreviation of structural/config.yaml
#   --check                  find and show the inputs, then stop (changes nothing)
#   --yes                    do not ask before starting
#   --submit                 SLURM: check the inputs and ask here, then do the rest (downloads,
#                            images, configs) in a job: 16 CPUs, 64 GB, 24 h; the annotation
#                            is not started
#  Inputs: default = structural/config.yaml, else the folders in structural/inputs/
#   --genome FILE            unmasked genome FASTA, simple headers
#   --proteins FILE [...]    protein FASTA of close relatives (OrthoDB Viridiplantae is added)
#   --rnaseq-dir DIR         trimmed paired-end RNA-seq (pattern found, or --rnaseq-r1 / --rnaseq-r2
#                            like "{lib}_R1.fq.gz"); with RNA-seq or Iso-Seq the predictor is braker4
#   --isoseq FILE            Iso-Seq / PacBio FLNC reads (.bam, .fa, .fq, optionally .gz)
#   --softmasked-genome FILE already soft-masked genome: skips EDTA
#  Annotation: default = structural/config.yaml
#   --predictor braker3|braker4   default: braker4 with RNA-seq and/or Iso-Seq, else braker3
#   --helixer / --no-helixer      Helixer genes at loci BRAKER missed
#   --utrs / --no-utrs            5'/3' UTRs (BRAKER4 transcripts, then Helixer)
#   --ncrna / --no-ncrna          also write <SP>.v3.with_ncRNA.gff3: + tRNA, rRNA, Rfam ncRNA genes
#                                 (BRAKER4 run_ncrna tools; downloads Rfam, ~400 MB)
#   --lncrna                 with --ncrna: + FEELnc lncRNAs (transcripts: StringTie on the Iso-Seq)
#   --busco-lineage NAME     BUSCO lineage (default: embryophyta_odb10; *_odb12 uses BUSCO 6)
#   --orthodb-version 11|12  OrthoDB Viridiplantae release to download (default: 12)
#  Functional databases
#   --iwgc-db DIR            folder with current/GenomesDatabase.v1.fixed.prot and
#                            herb_res_prots/total_KO_labeled.fasta (not public; ask the lab);
#                            default: functional/databases/, else the lab copy if this machine has it
#   --signalp-targetp DIR    SignalP 5.0b and TargetP 2.0 for Linux (folders signalp-5.0b/
#                            targetp-2.0/ or their .tar.gz; DTU licence); default:
#                            functional/inputs/signalp_targetp/ if it exists
#   --databases-from DIR     reuse a complete functional databases/ folder (hard links or copy)
#  Machine
#   --executor local|slurm   default: slurm if sbatch is on PATH, else local
#   --cores N                most threads of one step (default: local, all cores of this
#                            machine; slurm, 128, so each step uses its own default)
#   --slurm-account NAME     slurm: account (default: your SLURM default account)
#   --slurm-partition NAME   slurm: partition for the steps (default: the cluster's)
#   --slurm-gpu-partition NAME   slurm: partition with GPUs for Helixer (else Helixer runs on CPU)
#   --conda-env NAME         conda environment for Snakemake (default: iwgc)
#   --images-from DIR        reuse .sif images from DIR (symlinked) instead of pulling them
#   --skip-downloads         download nothing; only report what is missing
#   --modules LIST           structural,functional (default: both)
# END

# ------------------------------------------------------------------ options
ARGS=("$@"); SUBMIT=false   # ARGS: given again to setup.sh in the job of --submit
PROJECT=""; SP=""; GENOME=""; PROTEINS=(); RNASEQ=""; R1=""; R2=""
ISOSEQ=""; SOFTMASKED=""; PREDICTOR=""; OPTS=(); LINEAGE=""
ODB=12; IWGC_DB=""; DB_FROM=""; EXECUTOR=""; CORES=""; ACCOUNT=""; PARTITION=""; GPU_PARTITION=""
ENV_NAME=iwgc; IMAGES_FROM=""; SIGTARP=""; SKIP_DL=false; MODULES="structural,functional"; CHECK=false; YES=false
# lab copy of the IWGC functional databases, used when --iwgc-db is not given
IWGC_DB_DEFAULTS=(/mnt/ufs18/rs-028/Weed_lab/software/IWGC_functional_databases)
# lab copy of BUSCO lineages, used only when the BUSCO server does not answer
BUSCO_DEFAULTS=(/mnt/ufs18/rs-028/Weed_lab/software/databases/busco_downloads)
while [ $# -gt 0 ]; do
  case "$1" in
    --project) PROJECT=$2; shift 2 ;;
    --species) SP=$2; shift 2 ;;
    --check) CHECK=true; shift ;;
    --yes|-y) YES=true; shift ;;
    --submit) SUBMIT=true; shift ;;
    --genome) GENOME=$2; shift 2 ;;
    --proteins) shift; while [ $# -gt 0 ] && [ "${1#--}" = "$1" ]; do PROTEINS+=("$1"); shift; done ;;
    --rnaseq-dir) RNASEQ=$2; shift 2 ;;
    --rnaseq-r1) R1=$2; shift 2 ;;
    --rnaseq-r2) R2=$2; shift 2 ;;
    --isoseq) ISOSEQ=$2; shift 2 ;;
    --softmasked-genome) SOFTMASKED=$2; shift 2 ;;
    --predictor) PREDICTOR=$2; shift 2 ;;
    --helixer) OPTS+=(helixer=true); shift ;;
    --no-helixer) OPTS+=(helixer=false); shift ;;
    --utrs) OPTS+=(add_utrs=true); shift ;;
    --no-utrs) OPTS+=(add_utrs=false); shift ;;
    --ncrna) OPTS+=(ncrna=true); shift ;;
    --no-ncrna) OPTS+=(ncrna=false ncrna_lncrna=false); shift ;;
    --lncrna) OPTS+=(ncrna=true ncrna_lncrna=true); shift ;;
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
[ -n "$PROJECT" ] || PROJECT=$REPO
if [ -z "$EXECUTOR" ]; then command -v sbatch >/dev/null 2>&1 && EXECUTOR=slurm || EXECUTOR=local; fi
[ "$EXECUTOR" = local ] || [ "$EXECUTOR" = slurm ] || { echo "--executor must be local or slurm" >&2; exit 1; }
if [ "$EXECUTOR" = slurm ] && [ -z "$ACCOUNT" ] && command -v sacctmgr >/dev/null 2>&1; then
  ACCOUNT=$(sacctmgr -n -P show user "$USER" format=defaultaccount 2>/dev/null | head -1 || true)
fi
if $SUBMIT && [ "$EXECUTOR" != slurm ]; then
  echo "ERROR: --submit needs SLURM (sbatch on PATH, and not --executor local)" >&2; exit 1
fi
case ",$MODULES," in *,structural,*) DO_S=true ;; *) DO_S=false ;; esac
case ",$MODULES," in *,functional,*) DO_F=true ;; *) DO_F=false ;; esac

say()  { printf '\n== %s\n' "$*"; }
warn() { printf 'WARNING: %s\n' "$*" >&2; MISSING+=("$*"); }
MISSING=()
abspath() { (cd "$(dirname "$1")" && printf '%s/%s\n' "$(pwd -P)" "$(basename "$1")"); }
fetch() {  # fetch URL FILE: FILE appears only when the download is complete
  # a cut download continues where it stopped (FILE.part), also in a later run of setup.sh
  # it gives up after 10 tries in a row that bring nothing new (servers can refuse connections for minutes)
  local try=1 rc size best=0 wait bar=--progress=dot:giga
  [ -t 2 ] && bar="-q --show-progress"
  while [ $try -le 10 ]; do
    rc=0
    if command -v wget >/dev/null 2>&1; then wget $bar -c --tries=1 --timeout=60 -O "$2.part" "$1" || rc=$?
    else curl -fL --connect-timeout 60 --speed-limit 1000 --speed-time 60 -C - -o "$2.part" "$1" || rc=$?; fi
    if [ $rc != 0 ]; then
      # curl cannot continue (server without ranges, or nothing left to get): start again
      size=$(stat -c %s "$2.part" 2>/dev/null || echo 0)
      if [ "$size" -gt "$best" ]; then best=$size; try=1; else try=$((try + 1)); fi
      command -v wget >/dev/null 2>&1 || case $rc in 22|33|36) rm -f "$2.part" ;; esac
      [ $try -le 10 ] || break
      wait=$((try * ${FETCH_WAIT:-10})); [ $wait -le 60 ] || wait=60
      echo "download interrupted ($size bytes so far), trying again in $wait s: $1" >&2; sleep $wait
      continue
    fi
    # the whole file is there; .gz files carry a checksum
    if [[ "$1" != *.gz ]] || gzip -t "$2.part" 2>/dev/null; then mv "$2.part" "$2"; return 0; fi
    echo "damaged download, starting again: $1" >&2; rm -f "$2.part"; try=$((try + 1))
  done
  echo "could not download $1" >&2
  return 1
}
fetch_gunzip() {  # fetch_gunzip URL.gz FILE: download and decompress; FILE appears only when complete
  [ -s "$2.gz" ] && gzip -t "$2.gz" 2>/dev/null || { rm -f "$2.gz"; fetch "$1" "$2.gz" || return 1; }
  gunzip -c "$2.gz" > "$2.tmp" && mv "$2.tmp" "$2" && rm -f "$2.gz"
}
busco_up() {  # does the BUSCO server answer? (when it is down, busco and compleasm wait for a very long time)
  local u=https://busco-data.ezlab.org/v5/data/file_versions.tsv i
  for i in 1 2 3; do
    if command -v curl >/dev/null 2>&1; then curl -fsL -o /dev/null --max-time 20 "$u" && return 0
    else wget -q -O /dev/null --tries=1 --timeout=20 "$u" && return 0; fi
  done
  return 1
}
lineage_ok() {  # lineage_ok DIR: a BUSCO lineage with all its models
  local n; n=$(sed -n 's/^number_of_BUSCOs=//p' "$1/dataset.cfg" 2>/dev/null) || return 1
  [ -n "$n" ] && [ "$(find -L "$1/hmms" -name '*.hmm' 2>/dev/null | wc -l)" -eq "$n" ]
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
# local: the cores of this machine. SLURM: each step is its own job, so the
# machine running setup.sh does not limit the threads (they are capped per step)
if [ -z "$CORES" ]; then [ "$EXECUTOR" = slurm ] && CORES=128 || CORES=$(nproc); fi
# threads of the work done by setup.sh itself (nproc = the CPUs of the job, in a job)
HERE=$(nproc); [ "$HERE" -le "$CORES" ] || HERE=$CORES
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
# the environment's own python (cluster modules can put another python3 first on PATH)
PY=python3; [ -x "${CONDA_PREFIX:-}/bin/python3" ] && PY=$CONDA_PREFIX/bin/python3
"$PY" -c "import yaml" || { echo "ERROR: python of conda environment '$ENV_NAME' has no PyYAML" >&2; exit 1; }
snakemake --version >/dev/null

mkdir -p "$PROJECT"; PROJECT=$(cd "$PROJECT" && pwd -P)
# container caches and temporary files in the project, not in $HOME (often small)
mkdir -p "$PROJECT/tmp/cache"
export SINGULARITY_CACHEDIR=$PROJECT/tmp/cache APPTAINER_CACHEDIR=$PROJECT/tmp/cache
export SINGULARITY_TMPDIR=$PROJECT/tmp APPTAINER_TMPDIR=$PROJECT/tmp TMPDIR=$PROJECT/tmp
CFG() { "$PY" "$REPO/common/configure.py" "$@"; }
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
${ACCOUNT:+  slurm_account: "$ACCOUNT"
}${PARTITION:+  slurm_partition: "$PARTITION"
}  runtime: 4320
  mem_mb: 16000
set-resources:
  busco:
    mem_mb: 64000
  minimap2:
    mem_mb: 64000
  ncrna_cmscan:
    mem_mb: 48000
  ncrna_feelnc:
    mem_mb: 64000
  interproscan:
    mem_mb: 32000
  multiloc:
    mem_mb: 32000
EOF
  fi
}

# ================================================================== INPUTS
S=$PROJECT/structural; F=$PROJECT/functional
copy_module() {  # copy_module NAME: Snakefile, scripts and config.yaml into the project
  local m=$PROJECT/$1
  mkdir -p "$m/inputs" "$m/images"
  [ "$m" -ef "$REPO/$1" ] && return 0      # the project is this repository
  cp "$REPO/$1/Snakefile" "$m/"
  rm -rf "$m/scripts" && cp -r "$REPO/$1/scripts" "$m/scripts"
  [ -f "$m/config.yaml" ] || cp "$REPO/$1/config.yaml" "$m/config.yaml"
}
mkdir -p "$PROJECT/tmp"
copy_module structural      # the inputs and species code are read from structural/
$DO_F && copy_module functional
cfg_get() { "$PY" -c 'import sys, yaml; print((yaml.safe_load(open(sys.argv[1])) or {}).get(sys.argv[2]) or "")' "$1" "$2"; }

DETECT=("$PY" "$REPO/common/detect_inputs.py" --module "$S")
[ -n "$SP" ] && DETECT+=(--species "$SP")
[ -n "$GENOME" ] && DETECT+=(--genome "$GENOME")
[ -n "$SOFTMASKED" ] && DETECT+=(--softmasked "$SOFTMASKED")
[ ${#PROTEINS[@]} -gt 0 ] && DETECT+=(--proteins "${PROTEINS[@]}")
[ -n "$ISOSEQ" ] && DETECT+=(--isoseq "$ISOSEQ")
[ -n "$RNASEQ" ] && DETECT+=(--rnaseq-dir "$RNASEQ")
[ -n "$R1" ] && DETECT+=(--rnaseq-r1 "$R1")
[ -n "$R2" ] && DETECT+=(--rnaseq-r2 "$R2")
[ -n "$PREDICTOR" ] && DETECT+=(--predictor "$PREDICTOR")
[ -n "$LINEAGE" ] && DETECT+=(--busco-lineage "$LINEAGE")
for o in "${OPTS[@]+"${OPTS[@]}"}"; do DETECT+=(--opt "$o"); done

# IWGC functional databases: --iwgc-db, functional/databases/, else the lab copy
IWGC_HAVE=false
[ -s "$F/databases/current/GenomesDatabase.v1.fixed.prot" ] && [ -s "$F/databases/herb_res_prots/total_KO_labeled.fasta" ] && IWGC_HAVE=true
if [ -z "$IWGC_DB" ] && ! $IWGC_HAVE; then
  for d in "${IWGC_DB_DEFAULTS[@]}"; do [ -s "$d/current/GenomesDatabase.v1.fixed.prot" ] && { IWGC_DB=$d; break; }; done
fi
if [ -z "$SIGTARP" ] && ls -d "$F/inputs/signalp_targetp"/signalp-5.0b* "$F/inputs/signalp_targetp"/targetp-2.0* >/dev/null 2>&1; then
  SIGTARP=$(cd "$F/inputs/signalp_targetp" && pwd -P)
fi

say "Inputs found (project: $PROJECT)"
if $DO_S; then
  "${DETECT[@]}" || { echo; echo "Fix the above, then run setup.sh again (see --help)." >&2; exit 1; }
else
  [ -n "$SP" ] || SP=$(cfg_get "$S/config.yaml" species_abbreviation)
  [ -n "$SP" ] || { echo "--species is required (or species_abbreviation in $S/config.yaml)" >&2; exit 1; }
  printf '  %-23s  %s\n' "Species code" "$SP"
fi
row() { printf '  %-23s  %s\n' "$1" "$2"; }
if $DO_F; then
  if $IWGC_HAVE; then row "IWGC databases" "functional/databases/"
  elif [ -n "$IWGC_DB" ]; then row "IWGC databases" "$IWGC_DB  -> functional/databases/"
  else row "IWGC databases" "not found: put current/ and herb_res_prots/ in functional/databases/ or give --iwgc-db"; fi
  if [ -e "$F/images/sigtarp.sif" ]; then row "SignalP/TargetP" "images/sigtarp.sif"
  elif [ -n "$IMAGES_FROM" ] && [ -e "$IMAGES_FROM/sigtarp.sif" ]; then row "SignalP/TargetP" "$IMAGES_FROM/sigtarp.sif"
  elif [ -n "$SIGTARP" ]; then row "SignalP/TargetP" "$SIGTARP  -> built into images/sigtarp.sif"
  else row "SignalP/TargetP" "not found: put signalp-5.0b and targetp-2.0 (DTU) in functional/inputs/signalp_targetp/"; fi
fi
if [ "$EXECUTOR" = slurm ]; then row "Machine" "SLURM, account ${ACCOUNT:-cluster default}, partition ${PARTITION:-cluster default}"
else row "Machine" "this machine, $CORES cores"; fi
$CHECK && { echo; echo "(--check: nothing was changed)"; exit 0; }
# two setup.sh in the same project would write the same files
JOBID_FILE=$PROJECT/tmp/setup_job.id
if [ "$EXECUTOR" = slurm ] && [ -s "$JOBID_FILE" ]; then
  OLD=$(cat "$JOBID_FILE")
  if [ "$OLD" != "${SLURM_JOB_ID:-}" ] && [ -n "$(squeue -h -j "$OLD" 2>/dev/null || true)" ]; then
    echo "setup.sh is already running for this project in job $OLD (log: $PROJECT/setup_$OLD.log)" >&2; exit 1
  fi
fi
CPU_LIMIT=$(ulimit -t)
if [ "$EXECUTOR" = slurm ] && ! $SUBMIT && [ -z "${SLURM_JOB_ID:-}" ] && [ "$CPU_LIMIT" != unlimited ]; then
  printf '\nNote: this machine stops every process after %s minutes of CPU time, which can cut\nthe preparation of the databases. ./setup.sh --submit does it in a SLURM job.\n' $((CPU_LIMIT / 60))
fi
if ! $YES && [ -t 0 ]; then
  read -r -p "Continue (download what is missing, write the configs)? [Y/n] " ans
  case "$ans" in [nN]*) echo "stopped"; exit 0 ;; esac
fi
if $SUBMIT; then
  JOB=$PROJECT/tmp/setup_job.sh
  { echo '#!/usr/bin/env bash'
    echo "# written by setup.sh --submit: the same command, in a SLURM job"
    printf 'cd %q || exit 1\nexec bash %q --yes' "$PWD" "$REPO/setup.sh"
    for a in "${ARGS[@]}"; do [ "$a" = --submit ] || printf ' %q' "$a"; done
    echo; } > "$JOB"
  ID=$(sbatch --parsable --job-name="setup-$SP" ${ACCOUNT:+-A "$ACCOUNT"} ${PARTITION:+-p "$PARTITION"} \
    --nodes=1 --ntasks=1 --cpus-per-task=16 --mem=64G --time=1-00:00:00 --export=ALL \
    --open-mode=append --output="$PROJECT/setup_%j.log" "$JOB") || { echo "ERROR: sbatch did not accept the job" >&2; exit 1; }
  ID=${ID%%;*}; echo "$ID" > "$JOBID_FILE"
  LOG=$PROJECT/setup_$ID.log
  printf '\nSubmitted: job %s. You can close this terminal.\n' "$ID"
  echo "  progress:  tail -f $LOG"
  echo "  state:     squeue -j $ID"
  echo "The log ends with 'Still missing' (if anything is) and 'Next', the commands that start"
  echo "the annotation. If the job is cut, run ./setup.sh --submit again: it continues."
  exit 0
fi
if $DO_S; then
  "${DETECT[@]}" --apply --out "$PROJECT/tmp/inputs.sh" >/dev/null
  source "$PROJECT/tmp/inputs.sh"
fi

# ================================================================== STRUCTURAL
if $DO_S; then
  say "Structural module: $S"
  SET+=(volume_name="$S" braker_species="${SP}_v3"
       edta_threads="$(min 8 "$CORES")" minimap2_threads="$(min 32 "$CORES")" braker_threads="$(min 48 "$CORES")"
       busco_threads="$(min 16 "$CORES")" ncrna_threads="$(min 16 "$CORES")")

  # proteins: + OrthoDB Viridiplantae, unless one is already listed
  PF=("${PROTEIN_FILES[@]+"${PROTEIN_FILES[@]}"}")
  if ! $HAS_ODB; then
    ODB_FA=Viridiplantae.odb$ODB.fa
    if [ ! -s "$S/inputs/$ODB_FA" ]; then
      if $SKIP_DL; then warn "OrthoDB Viridiplantae missing: $S/inputs/$ODB_FA"
      else echo "downloading OrthoDB v$ODB Viridiplantae"
        fetch_gunzip "https://bioinf.uni-greifswald.de/bioinf/partitioned_odb$ODB/Viridiplantae.fa.gz" "$S/inputs/$ODB_FA" \
          || warn "OrthoDB download failed: run setup.sh again (it continues where it stopped)"; fi
    fi
    PF+=("$ODB_FA")
  fi
  SET+=("protein_files=[$(IFS=,; echo "${PF[*]}")]")

  # BUSCO lineage + image
  if [[ "$LINEAGE" == *_odb12 ]]; then BIMG=busco_v6.1.0.sif; BURI=docker://ezlabgva/busco:v6.1.0_cv2
  else BIMG=busco.sif; BURI=docker://ezlabgva/busco:v5.8.2_cv1; fi
  SET+=(busco_lineage="busco_downloads/lineages/$LINEAGE" busco_image="images/$BIMG")

  # images
  pull "$S" "$BIMG" "$BURI"
  pull "$S" samtools.sif docker://staphb/samtools:1.19
  pull "$S" gffread.sif docker://quay.io/biocontainers/gffread:0.12.7--h077b44d_6
  if [ "$PREDICTOR" = braker3 ]; then
    if $HAS_ISOSEQ; then pull "$S" braker3_isoseq.sif docker://teambraker/braker3:isoseq; else pull "$S" braker3.sif docker://teambraker/braker3:latest; fi
  else
    pull "$S" braker3.sif docker://teambraker/braker3:v3.1.1   # TSEBRA (Helixer) and UTR steps
  fi
  $HAS_ISOSEQ && pull "$S" minimap2.sif docker://staphb/minimap2:2.26
  if ! $HAS_SOFTMASKED; then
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
    fi
    RF=$S/rfam
    if [ ! -s "$RF/Rfam.cm.i1m" ]; then
      if $SKIP_DL; then warn "Rfam missing: $RF (Rfam.cm, Rfam.clanin, family.txt from https://ftp.ebi.ac.uk/pub/databases/Rfam/CURRENT/)"
      else
        mkdir -p "$RF"; U=https://ftp.ebi.ac.uk/pub/databases/Rfam/CURRENT
        echo "downloading Rfam"
        ok=true
        [ -s "$RF/Rfam.cm" ] || fetch_gunzip "$U/Rfam.cm.gz" "$RF/Rfam.cm" || ok=false
        [ -s "$RF/Rfam.clanin" ] || fetch "$U/Rfam.clanin" "$RF/Rfam.clanin" || ok=false
        [ -s "$RF/family.txt" ] || fetch_gunzip "$U/database_files/family.txt.gz" "$RF/family.txt" || ok=false
        if ! $ok; then warn "Rfam download failed: run setup.sh again (it continues where it stopped)"
        elif [ -e "$S/images/infernal.sif" ]; then
          $SING exec -B "$S" "$S/images/infernal.sif" cmpress -F "$RF/Rfam.cm" >/dev/null \
            || { rm -f "$RF"/Rfam.cm.i1?; warn "could not index Rfam.cm (cmpress); the ncrna_cmscan step will do it"; }
        fi
      fi
    fi
    SET+=(rfam_dir="rfam")
  fi

  # BUSCO lineage files
  L=$S/busco_downloads/lineages/$LINEAGE; BUSCO_UP=""
  if ! lineage_ok "$L"; then
    if $SKIP_DL; then warn "BUSCO lineage missing or incomplete: $L"
    else
      if [ -e "$L" ]; then mv "$L" "$L.incomplete.$(date +%Y%m%d%H%M%S)"; echo "the BUSCO lineage was incomplete: moved to $L.incomplete.*"; fi
      busco_up && BUSCO_UP=true || BUSCO_UP=false
      if $BUSCO_UP && [ -e "$S/images/$BIMG" ]; then
        echo "downloading the BUSCO lineage $LINEAGE"
        (cd "$S" && timeout 3600 $SING exec -B "$S" "images/$BIMG" busco --download "$LINEAGE") || true
      fi
      if ! lineage_ok "$L"; then
        for d in "${BUSCO_DEFAULTS[@]}"; do
          lineage_ok "$d/lineages/$LINEAGE" || continue
          echo "BUSCO server not available: copying $LINEAGE ($(grep creation_date "$d/lineages/$LINEAGE/dataset.cfg")) from $d"
          rm -rf "$L.part"; mkdir -p "$(dirname "$L")"
          cp -rL "$d/lineages/$LINEAGE" "$L.part" && { [ ! -e "$L" ] || rm -rf "$L"; } && mv "$L.part" "$L"
          [ -e "$S/busco_downloads/file_versions.tsv" ] || cp "$d/file_versions.tsv" "$S/busco_downloads/" 2>/dev/null || true
          break
        done
      fi
      lineage_ok "$L" || warn "could not download the BUSCO lineage $LINEAGE (BUSCO server down?): run setup.sh again later"
    fi
  fi

  # compleasm (BRAKER4) needs its own markers and the eukaryota lineage next to the
  # BUSCO files; with them BRAKER4 does not depend on the BUSCO server
  CL=$S/busco_downloads/lineages
  if [ "$PREDICTOR" = braker4 ] && { [ ! -e "$CL/$LINEAGE.done" ] || [ ! -e "$CL/eukaryota_${LINEAGE##*_}.done" ]; }; then
    if $SKIP_DL || [ ! -e "$S/images/braker3.sif" ]; then warn "compleasm lineage missing: $CL/$LINEAGE.done"
    else
      [ -n "$BUSCO_UP" ] || { busco_up && BUSCO_UP=true || BUSCO_UP=false; }
      $BUSCO_UP && echo "downloading the compleasm lineage"
      mkdir -p "$CL"
      $BUSCO_UP && timeout 3600 $SING exec -B "$S" "$S/images/braker3.sif" env PYTHONNOUSERSITE=1 /opt/conda/bin/python3 /opt/compleasm_kit/compleasm.py \
        download "${LINEAGE%_*}" --odb "${LINEAGE##*_}" -L "$CL" || warn "could not download the compleasm lineage $LINEAGE (BUSCO server down?): run setup.sh again before the annotation"
    fi
  fi

  # BRAKER4 workflow: own clone + Snakemake 8 environment + profile
  if [ "$PREDICTOR" = braker4 ]; then
    T=$PROJECT/tools; B4=$T/BRAKER4; B4ENV=$T/envs/braker4
    mkdir -p "$T"
    if [ ! -d "$B4" ]; then git clone -q https://github.com/Gaius-Augustus/BRAKER4.git "$B4" && git -C "$B4" checkout -q 6a5ee16591a0a15872aa838d9dee68e54f614ee0; fi
    if [ ! -x "$B4ENV/bin/snakemake" ]; then
      conda create -y -q -p "$B4ENV" -c conda-forge python=3.11 pip >/dev/null
      # no PYTHONPATH/PYTHONHOME: a cluster's Python module would make pip touch its packages
      env -u PYTHONPATH -u PYTHONHOME PYTHONNOUSERSITE=1 PIP_CONFIG_FILE=/dev/null PIP_KEYRING_PROVIDER=disabled \
        "$B4ENV/bin/pip" install -q snakemake==8.18.2 snakemake-executor-plugin-slurm==2.6.0 \
          snakemake-executor-plugin-slurm-jobstep==0.6.1 snakemake-interface-common==1.24.0 \
          snakemake-interface-executor-plugins==9.4.0 pandas
      # all pinned: slurm-jobstep 0.6.2 (2026-12) needs a newer Snakemake than 8.18.2
    fi
    cat > "$T/braker4_env.sh" <<EOF
# BRAKER4's Snakemake 8 (sourced by the structural braker rule)
export PATH="$B4ENV/bin:\$PATH" PYTHONNOUSERSITE=1
unset PYTHONPATH PYTHONHOME
export SINGULARITY_CACHEDIR="$PROJECT/tmp" APPTAINER_CACHEDIR="$PROJECT/tmp"
EOF
    mkdir -p "$T/braker4_profile" "$T/singularity_images"
    B4BINDS="-B $PROJECT$(for b in "${BINDS[@]+"${BINDS[@]}"}"; do printf ' -B %s' "$b"; done)"
    # compleasm 0.2.8 stops when the BUSCO server is down even with the lineages on
    # disk (it catches its own URLError, not urllib's): a corrected copy is mounted over it
    if [ ! -s "$T/compleasm.py" ] && [ -e "$S/images/braker3.sif" ]; then
      $SING exec "$S/images/braker3.sif" cat /opt/compleasm_kit/compleasm.py | sed 's/except URLError:/except OSError:/' > "$T/compleasm.py"
      chmod 755 "$T/compleasm.py"
    fi
    [ -s "$T/compleasm.py" ] && B4BINDS="$B4BINDS -B $T/compleasm.py:/opt/compleasm_kit/compleasm.py"
    if [ "$EXECUTOR" = slurm ]; then
      cat > "$T/braker4_profile/config.yaml" <<EOF
executor: slurm
jobs: 20
# without cores, Snakemake caps every job's threads at the CPUs of the job it runs in (2)
cores: $CORES
max-threads: $(min 48 "$CORES")
use-singularity: true
singularity-prefix: $T/singularity_images
singularity-args: '$B4BINDS --env "PREPEND_PATH=/opt/conda/bin"'
rerun-triggers: mtime
latency-wait: 120
default-resources:
${ACCOUNT:+  slurm_account: "$ACCOUNT"
}${PARTITION:+  slurm_partition: "$PARTITION"
}  tmpdir: "'$PROJECT/tmp'"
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
  say "Functional module: $F"
  mkdir -p "$F/databases"
  # functional only (no structural module set up here): --genome goes straight into functional/inputs/
  if ! $DO_S && [ -n "$GENOME" ]; then place "$GENOME" "$F/inputs"; GENOME_REL=$(basename "$GENOME"); fi
  [ -n "${GENOME_REL:-}" ] || GENOME_REL=$(cfg_get "$S/config.yaml" fasta_file)
  [ -n "$GENOME_REL" ] || warn "genome unknown: give --genome (fasta_file of functional/config.yaml is empty)"
  SET=(volume_name="$F" species_name="$SP" final_filtering_gff="$SP.v3.gff3" fasta_file="$GENOME_REL"
       mmseqs_threads="$(min 20 "$CORES")" interproscan_threads="$(min 30 "$CORES")" sigtarp_threads="$(min 20 "$CORES")"
       multiloc_jobs="$(min 20 "$CORES")")
  # the genome of the structural module (run.sh also takes it when it is missing)
  if [ -e "$S/inputs/$GENOME_REL" ] && [ ! -e "$F/inputs/$GENOME_REL" ]; then
    mkdir -p "$(dirname "$F/inputs/$GENOME_REL")"
    ln "$S/inputs/$GENOME_REL" "$F/inputs/$GENOME_REL" 2>/dev/null \
      || ln -s "$(readlink -f "$S/inputs/$GENOME_REL")" "$F/inputs/$GENOME_REL"
  fi
  if [ -L "$F/inputs/$GENOME_REL" ]; then
    SET+=("extra_binds=[$(dirname "$(readlink -f "$F/inputs/$GENOME_REL")")]")
  fi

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
  # databases are made in a .part folder and moved when complete, so an interrupted setup.sh leaves no half database
  if [ ! -s "$D/mmseqs_db/uniref50.dbtype" ]; then
    if $SKIP_DL || [ ! -e "$F/images/mmseqs2.sif" ]; then warn "UniRef50 missing: $D/mmseqs_db/uniref50"
    else echo "downloading UniRef50 (MMseqs2 database; large, takes hours)"; rm -rf "$D/mmseqs_db.part"; mkdir -p "$D/mmseqs_db" "$D/mmseqs_db.part"
      if $SING exec -B "$F" -B "$PROJECT/tmp" "$F/images/mmseqs2.sif" mmseqs databases UniRef50 "$D/mmseqs_db.part/uniref50" "$PROJECT/tmp/mmseqs_dl" --threads "$HERE" \
         && [ -s "$D/mmseqs_db.part/uniref50.dbtype" ]; then mv -f "$D/mmseqs_db.part"/* "$D/mmseqs_db/"
      else warn "UniRef50 download failed: run setup.sh again"; fi
      rm -rf "$PROJECT/tmp/mmseqs_dl" "$D/mmseqs_db.part"; fi
  fi
  if [ ! -s "$D/Pfam-A.hmm.h3m" ]; then
    if $SKIP_DL || [ ! -e "$F/images/hmmer3.sif" ]; then warn "Pfam-A missing: $D/Pfam-A.hmm"
    else echo "downloading Pfam-A"
      mkdir -p "$D/Pfam.part"
      { [ -s "$D/Pfam.part/Pfam-A.hmm" ] || fetch_gunzip https://ftp.ebi.ac.uk/pub/databases/Pfam/current_release/Pfam-A.hmm.gz "$D/Pfam.part/Pfam-A.hmm"; } \
        && $SING exec -B "$F" "$F/images/hmmer3.sif" hmmpress -f "$D/Pfam.part/Pfam-A.hmm" >/dev/null \
        && mv -f "$D/Pfam.part"/Pfam-A.hmm* "$D/" && rmdir "$D/Pfam.part" \
        || warn "Pfam-A download/hmmpress failed: run setup.sh again (it continues where it stopped)"; fi
  fi
  IPR=interproscan-5.77-108.0; IPR_MB=34240
  # complete = size of all data files of this release, without the index files (a cut
  # download of an older setup.sh left a folder that looked ready)
  ipr_ok() { [ "$(find -L "$1/data" -type f ! -name '*.h3[fimp]' -printf '%s\n' 2>/dev/null | awk '{ n += $1 } END { printf "%.0f", n / 1e6 }')" -ge "$IPR_MB" ]; }
  if [ -d "$D/$IPR/data" ] && [ ! -e "$D/$IPR.complete" ]; then
    echo "checking the InterProScan data"
    if ipr_ok "$D/$IPR"; then touch "$D/$IPR.complete"
    elif $SKIP_DL; then warn "InterProScan data incomplete: $D/$IPR"
    else
      mv "$D/$IPR" "$D/$IPR.incomplete.$(date +%Y%m%d%H%M%S)"
      echo "WARNING: the InterProScan data were incomplete: moved to $D/$IPR.incomplete.* (you can delete it)" >&2
    fi
  fi
  if [ ! -d "$D/$IPR/data" ]; then
    if $SKIP_DL; then warn "InterProScan data missing: $D/$IPR/data"
    else echo "downloading InterProScan 5.77-108.0 data (7 GB, 35 GB unpacked)"
      TGZ=$PROJECT/tmp/$IPR.tar.gz; X=$D/interproscan.part
      rm -rf "$X"; mkdir -p "$X"
      { [ -s "$TGZ" ] || fetch "https://ftp.ebi.ac.uk/pub/software/unix/iprscan/5/5.77-108.0/$IPR-64-bit.tar.gz" "$TGZ"; } \
        && tar -xzf "$TGZ" -C "$X" && ipr_ok "$X/$IPR" \
        && (cd "$X/$IPR" && $SING exec -B "$X/$IPR/data:/opt/interproscan/data" "$F/images/iprscan.sif" \
              bash -c "cd /opt/interproscan && python3 setup.py -f interproscan.properties") \
        && mv "$X/$IPR" "$D/$IPR" && touch "$D/$IPR.complete" && rm -rf "$X" "$TGZ" \
        || { rm -rf "$X"; warn "InterProScan data download/indexing failed: run setup.sh again (it continues where it stopped)"; }
    fi
  fi
  CFG "$F/config.yaml" "${SET[@]}"
  run_settings "$F"
fi

# ------------------------------------------------------------------ summary
MODS=(); $DO_S && MODS+=(structural); $DO_F && MODS+=(functional)
say "Dry run"
for m in "${MODS[@]}"; do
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
for m in "${MODS[@]}"; do
  [ -d "$PROJECT/$m" ] || continue
  if [ "$EXECUTOR" = slurm ]; then echo "cd $PROJECT/$m && ./submit_slurm.sh"; else echo "cd $PROJECT/$m && ./run.sh"; fi
done
$DO_S && $DO_F && echo "(functional after structural: it takes structural/final_outputs/$SP.v3.gff3 by itself)"
$DO_S || ! $DO_F || echo "(functional: put the structural GFF3 in functional/inputs/$SP.v3.gff3 first)"
