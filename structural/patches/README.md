# Patches to third-party workflows

## `braker4_genemark_es_local_tmp.patch`

BRAKER4 (Gaius-Augustus/BRAKER4, commit `6a5ee16`), `rules/genemark/run_genemark_es.smk`.

**Why.** For a 3.6 Gb genome (*Alopecurus myosuroides*) GeneMark-ES writes ~300,000 files in its working directory. Together with other projects this exceeded the MSU HPCC scratch limit of 1,000,000 files per user, and both runs failed.

**What it changes.**
- GeneMark-ES runs in a temporary directory on the node-local disk (SLURM TmpFS `/tmp/local/$SLURM_JOB_ID`, else `/tmp/local`, else `/tmp`). The job reserves it with `slurm_extra: --tmp=100G`.
- Only `genemark.gtf` is copied back; `gmes.log` is written to the output directory as before.
- If GeneMark-ES fails, its `*.log` files are saved to `GeneMark-ES/failed_run_logs/gmes_logs.tgz`. Without the patch the failure message is lost, because Snakemake deletes the outputs of a failed job and `bash -e` stopped the rule before its own error report.
- GeneMark-ES itself runs with the same command and the same inputs, so the predictions are unchanged.

**How to use.** Apply it to a separate clone and set `braker4_dir` to that clone:
```bash
cp -r BRAKER4 BRAKER4_localtmp     # or rsync without shared_data and symlink it
cd BRAKER4_localtmp && patch -p1 < .../structural/patches/braker4_genemark_es_local_tmp.patch
```
Used for *A. myosuroides* BASF and BAYER (2026-12-03).
