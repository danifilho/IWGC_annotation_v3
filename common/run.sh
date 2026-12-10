#!/usr/bin/env bash
# Run one module of the IWGC annotation pipeline v3 (structural or functional)
# from its working directory, on this machine or as a SLURM orchestrator.
#
#   ./run.sh              run in the foreground (local: all rules on this machine)
#   ./run.sh -n           dry run (show what would run)
#   ./run.sh [snakemake options]   extra options are passed to Snakemake
#
# Settings come from run_settings.sh (written by setup.sh) next to this script:
#   CONDA_ENV   conda env name or prefix with Snakemake (default: iwgc)
#   EXECUTOR    local | slurm   (slurm: every rule is its own SLURM job, using
#               profiles/slurm/config.yaml; run this script inside a small,
#               long SLURM job, e.g. submit_slurm.sh)
#   CORES       local: cores Snakemake may use (default: all of this machine)
#   CONDA_BASE  conda installation (default: `conda info --base`)
set -euo pipefail
WD="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$WD"
CONDA_ENV=iwgc; EXECUTOR=local; CORES=""; CONDA_BASE=""
[ -f run_settings.sh ] && source run_settings.sh

# --- conda environment (CONDA_BASE from run_settings.sh, else `conda` on PATH)
[ -n "$CONDA_BASE" ] || CONDA_BASE=$(conda info --base 2>/dev/null) \
  || { echo "ERROR: conda not found (put it on PATH or set CONDA_BASE in run_settings.sh)" >&2; exit 1; }
source "$CONDA_BASE/etc/profile.d/conda.sh"
set +u; conda activate "$CONDA_ENV"; set -u
# the environment's own python (cluster modules can put another python3 first on PATH)
PY=python3; [ -x "${CONDA_PREFIX:-}/bin/python3" ] && PY=$CONDA_PREFIX/bin/python3

# --- containers: singularity or apptainer (the rules call `singularity`)
if ! command -v singularity >/dev/null 2>&1; then
  if command -v apptainer >/dev/null 2>&1; then
    mkdir -p "$WD/tmp/bin"; ln -sf "$(command -v apptainer)" "$WD/tmp/bin/singularity"
    export PATH="$WD/tmp/bin:$PATH"
  else
    echo "ERROR: neither singularity nor apptainer is on PATH" >&2; exit 1
  fi
fi

# --- temporary files and caches inside the working directory
export TMPDIR=$WD/tmp APPTAINER_CACHEDIR=$WD/tmp SINGULARITY_CACHEDIR=$WD/tmp
export XDG_CACHE_HOME=$WD/tmp/cache
mkdir -p "$TMPDIR" "$XDG_CACHE_HOME"

# --- functional module: take the structural GFF3 if it is not in inputs/ yet
if [ -f scripts/iwgc_functional_gff.py ]; then
  "$PY" - <<'EOF'
import os, shutil, yaml
c = yaml.safe_load(open("config.yaml"))
# the structural GFF3, and the genome if it was only given to the structural module
for name, src in ((c["final_filtering_gff"], os.path.join("..", "structural", "final_outputs", c["final_filtering_gff"])),
                  (c["fasta_file"], os.path.join("..", "structural", "inputs", c["fasta_file"]))):
    dst = os.path.join("inputs", name)
    if not os.path.exists(dst) and os.path.exists(src):
        os.makedirs(os.path.dirname(dst), exist_ok=True)
        try:
            os.link(src, dst)
        except OSError:
            shutil.copy2(src, dst)
        print(f"took {src} -> {dst}")
EOF
fi

# --- container binds: volume_name + extra_binds of config.yaml
BINDS=$("$PY" -c 'import yaml; c = yaml.safe_load(open("config.yaml")); print(" ".join("-B " + p for p in [c["volume_name"]] + (c.get("extra_binds") or [])))')
VOL=$("$PY" -c 'import yaml; print(yaml.safe_load(open("config.yaml"))["volume_name"])')
if [ "$(cd "$VOL" 2>/dev/null && pwd -P)" != "$(pwd -P)" ]; then
  echo "ERROR: volume_name in config.yaml ($VOL) is not this directory ($WD)" >&2; exit 1
fi

echo "Host: $(hostname)  Start: $(date)  snakemake: $(snakemake --version)  executor: $EXECUTOR"
snakemake --unlock >/dev/null 2>&1 || true
COMMON=(--use-singularity --singularity-args "$BINDS" --rerun-triggers mtime
        --keep-going --rerun-incomplete --printshellcmds)
if [ "$EXECUTOR" = slurm ]; then
  snakemake --workflow-profile profiles/slurm "${COMMON[@]}" "$@"
else
  [ -n "$CORES" ] || CORES=$(nproc)
  snakemake --cores "$CORES" "${COMMON[@]}" "$@"
fi
echo "End: $(date)"
