# IWGC Genome Annotation Pipeline v3

Structural and functional genome annotation for the **International Weed Genomics Consortium (IWGC)**, built with Snakemake and Singularity. It runs on any Linux machine or SLURM cluster (developed on MSU ICER HPCC).

| Module | What it does | Main outputs |
|---|---|---|
| **Pre-processing** (`pre_processing_IWGC.py`, BRAKER4 only) | trim Illumina RNA-seq: FastQC → fastp → FastQC → MultiQC | trimmed read pairs, QC reports |
| **Structural** | **EDTA** TE annotation → bedtools soft-mask → **BRAKER4** with proteins + trimmed **Illumina RNA-seq** and/or **PacBio Iso-Seq** reads (IsoSeq mode, or dual mode with both); BRAKER3 for proteins only (or with `--predictor braker3`) → optional **Helixer** genes at loci BRAKER missed → GFF3 with IWGC gene IDs (+ optional UTRs) → BUSCO; optional ncRNA genes (tRNAscan-SE, barrnap, Infernal/Rfam, FEELnc) in a second GFF3 | `<SP>.v3.gff3`, proteins, CDS, BUSCO (+ `<SP>.v3.with_ncRNA.gff3`) |
| **Functional** | MMseqs2 (NCBI, UniRef50, herbicide resistance), InterProScan (with Pfam), TargetP, MultiLoc2, optional SignalP | `functional_annotation.tsv`, IWGC-format `<SP>.functional.gff3` |

On *Phalaris minor* (4.9 Gb, allotetraploid), BRAKER3 reached the same BUSCO completeness as the earlier MAKER pipeline (**95.9 % vs 96.1 %**) in **~11 h instead of ~5 days**.

📖 **Full documentation: [Wiki](https://github.com/danifilho/IWGC_annotation_v3/wiki)**. It covers every step, every config key, the [functional GFF3 format](https://github.com/danifilho/IWGC_annotation_v3/wiki/Functional-GFF3), [troubleshooting](https://github.com/danifilho/IWGC_annotation_v3/wiki/Troubleshooting) and the [*P. minor* results](https://github.com/danifilho/IWGC_annotation_v3/wiki/Phalaris-minor-Case-Study).

---

## 1. What you need

- **Linux** with **conda** ([Miniforge](https://github.com/conda-forge/miniforge)), **Singularity or Apptainer**, git and wget/curl. A SLURM cluster is optional: everything also runs on one machine.
- **Hardware** (examples): *A. palmeri* (384 Mb) on 64 CPUs / 250 GB RAM; *P. minor* (4.9 Gb) structural on 64 CPUs / 400 GB. A 15 Mb chromosome runs on 32 CPUs / 128 GB.
- **Your inputs:** the genome FASTA (simple headers), proteins of a close relative, and the RNA-seq evidence: trimmed Illumina pairs (BRAKER4; trim them with `preprocessing/`) and/or PacBio Iso-Seq FLNC reads.
- **The two IWGC functional databases** (NCBI protein set `GenomesDatabase.v1`, repaired, and the herbicide-resistance set). They are not public; lab members find them in `Weed_lab/software/IWGC_functional_databases/`. Everything else is public and downloaded by `setup.sh`.

## 2. Set up a project

The cloned repository is the project: put the inputs in its folders, then run `setup.sh`.

```bash
git clone https://github.com/danifilho/IWGC_annotation_v3.git MySp_v3
cd MySp_v3
```

**1. Inputs**: copy, hard-link or symlink them into their folders ([structural/inputs/README.md](structural/inputs/README.md)):

| Folder | What |
|---|---|
| `structural/inputs/genome/` | the genome FASTA (one file, simple headers) |
| `structural/inputs/proteins/` | proteins of close relatives (OrthoDB Viridiplantae is added) |
| `structural/inputs/rnaseq/` | trimmed RNA-seq pairs `<lib>_R1.fq.gz` / `<lib>_R2.fq.gz` → BRAKER4 (trim them with `preprocessing/`) |
| `structural/inputs/isoseq/` | Iso-Seq FLNC reads (one file) |
| `structural/inputs/softmasked/` | optional: a soft-masked genome, so EDTA is skipped |
| `functional/databases/` | the two IWGC databases, `current/` and `herb_res_prots/` (lab members: they are taken from `Weed_lab/software/IWGC_functional_databases/` when missing) |
| `functional/inputs/signalp/` | optional: your own copy of SignalP 5.0b for Linux ([why](#licences-of-the-tools)) |

Or leave a folder empty and write the path in `structural/config.yaml` (`fasta_file`, `protein_files`, `rnaseq_dir`, `isoseq_reads`, `softmasked_genome`; absolute, or relative to `inputs/`).

**2. `structural/config.yaml`**: set `species_abbreviation` (prefix of every gene ID, e.g. `AmaPa`) and the options: `helixer`, `add_utrs`, `ncrna` (+ `ncrna_lncrna`), `busco_lineage`.

**3. `./setup.sh`** finds the inputs and shows them:

```
  Species code             AmaPa   [config.yaml]
  Genome                   genome/AmaPa.fa  (391 Mb)   [inputs/genome/]
  Soft-masked genome       -  -> EDTA masks the genome
  Proteins                 proteins/relative.fa + OrthoDB Viridiplantae (downloaded)   [inputs/proteins/]
  Iso-Seq reads            isoseq/AmaPa.flnc.bam   [inputs/isoseq/]
  RNA-seq (trimmed pairs)  21 libraries in .../structural/inputs/rnaseq  ({lib}_R1.fq.gz)   [inputs/rnaseq/]
  Predictor                braker4 (dual mode: + Iso-Seq)   [RNA-seq found]
  Options                  Helixer, UTRs, ncRNA   [config.yaml]
  Machine                  SLURM, account general, partition cluster default
Continue (download what is missing, write the configs)? [Y/n]
```

If an input is missing or unclear (no genome, two genome files, no species code), it says what to put where and stops. `./setup.sh --check` only shows what it found. Then it:
- creates the conda environment `iwgc` (`environment.yml`);
- pulls the container images, each fixed by its sha256 digest ([CONTAINERS.md](CONTAINERS.md)); EDTA and MultiLoc2 are built from the recipes in `*/containers/`, which needs `--fakeroot`;
- downloads OrthoDB Viridiplantae, the BUSCO lineage, the Helixer model, Rfam (`ncrna`), UniRef50 and the InterProScan data (large);
- for BRAKER4, installs its workflow and environment;
- writes both `config.yaml` files and the run scripts for this machine (SLURM when `sbatch` is there);
- ends with a dry run of both modules and a list of anything still missing.

**On a SLURM cluster, `./setup.sh --submit`** checks the inputs and asks in the terminal, then does the downloads in a job (16 CPUs, 64 GB, up to 24 h), so a closed connection or the CPU time limit of a login node does not cut them. The log is `setup_<job>.log`; it ends with what is still missing and the next commands. The annotation is not started. The compute nodes need internet access; if an image cannot be built there, the log says so.

Every option overrides what it finds: `--species`, `--genome`, `--proteins`, `--rnaseq-dir`, `--isoseq`, `--softmasked-genome`, `--helixer`/`--no-helixer`, `--utrs`, `--ncrna`/`--lncrna`, `--busco-lineage`, `--slurm-account`, `--slurm-partition`, `--slurm-gpu-partition` (Helixer on a GPU), `--images-from DIR` and `--databases-from DIR` (reuse what you have), `--project DIR` (another folder than the repository), `--yes` (do not ask). All options: `./setup.sh --help`. All config keys: [Configuration](https://github.com/danifilho/IWGC_annotation_v3/wiki/Configuration). Manual setup, image list and database downloads: [Installation and setup](https://github.com/danifilho/IWGC_annotation_v3/wiki/Installation-and-Setup).

> Containers see only the module folder and the folders in `extra_binds`. setup.sh adds the folders that symlinked inputs point to.

## 3. Run

```bash
cd structural
./run.sh -n                     # dry run
./run.sh                        # this machine;  on SLURM: ./submit_slurm.sh
cd ../functional
./run.sh                        # takes structural/final_outputs/MySp.v3.gff3 by itself
```

- **Timing on 64 CPUs:**
  - structural: EDTA ~16 h for 384 Mb (skip it with `--softmasked-genome`), then BRAKER4 ~12 h for *A. palmeri*;
  - functional: about a day, with InterProScan as the bottleneck.
- **Re-running:** `run.sh` resumes where it stopped.
- **Checking errors:** `--keep-going` does not stop on errors, so check with `grep -n "Error in rule" *.err .snakemake/log/*.log`.
- **Pre-processing** (BRAKER4 only, raw Illumina reads): `preprocessing/pre_processing_IWGC.py trim`. See `preprocessing/pre_processing_IWGC.sb`.

NCBI GeneIDs (the `Dbxref` of the functional GFF3) are filled by the `ncbi_geneid` rule, which streams NCBI `gene2refseq`. The node therefore needs internet, or set `ncbi_gene2refseq` to a local copy. `ncbi_geneid_previous_gffs` reuses the GeneIDs of the species' older IWGC release.

## 4. Main outputs

| File | Content |
|---|---|
| `structural/final_outputs/<SP>.v3.gff3` | gene models with IWGC IDs; column 2 = `BRAKER4`/`BRAKER3` or `Helixer` per line |
| `structural/final_outputs/<SP>.v3.with_ncRNA.gff3` | (`ncrna: true`) the same genes + ncRNA genes (`ncRNA_gene` → `tRNA`, `rRNA`, `snoRNA`, ... → `exon`; IDs with `n`, e.g. `MySpChr01n000010`); counts in `<SP>.v3.ncRNA_summary.tsv` |
| `structural/final_outputs/<SP>.v3.{proteins,cds,longest.proteins}.fa` | sequences |
| `structural/busco_outputs/<SP>.v3.busco_summary.txt` | BUSCO |
| `functional/functional_outputs/functional_annotation.tsv` | one row per protein: position, NCBI / UniRef50 / herbicide-resistance hits, InterPro, GO, Pfam (from InterProScan), SignalP (`not run` without a copy of it), TargetP, MultiLoc2 |
| `functional/functional_outputs/<SP>.functional.gff3` | **release GFF3**: structure + `Dbxref`, `Ontology_term`, `pfam`, `Note` per gene ([format](https://github.com/danifilho/IWGC_annotation_v3/wiki/Functional-GFF3)) |

Every output: [Running and outputs](https://github.com/danifilho/IWGC_annotation_v3/wiki/Running-and-Outputs). Example results for *P. minor*: [`results/PhaMi/`](results/PhaMi/).

## 5. Repository layout

```
VERSION          version of the pipeline (`./setup.sh --version`)
CONTAINERS.md    every container image, with version and digest
setup.sh         prepares a project (environment, images, databases, configs)
environment.yml  conda environment (Snakemake + helpers)
common/          run.sh (copied into each module), configure.py (config editing), detect_inputs.py (finds the inputs)
preprocessing/   pre_processing_IWGC.py (RNA-seq trimming), pre_processing_IWGC.sb
structural/      Snakefile, config.yaml, inputs/ (your inputs), scripts/, containers/ (EDTA recipe), patches/
functional/      Snakefile, config.yaml, databases/, inputs/, scripts/, containers/ (MultiLoc2 recipe)
results/PhaMi/   example outputs (GFF3, TSV, BUSCO, comparisons)
```

## Licences of the tools

The pipeline runs tools of other groups, and some limit how they may be used. Please check that your use is allowed:

| Tool | What to know |
|---|---|
| **GeneMark** (inside the BRAKER images) | free for academic, non-profit and U.S. government users; others need a licence from its authors ([terms](https://genemark.bme.gatech.edu/license_download.cgi)) |
| **TargetP 2.0** | `setup.sh` downloads it from its [authors' repository](https://github.com/JJAlmagro/TargetP-2.0) (CC BY-NC-SA 4.0): non-commercial use only. `--no-targetp` leaves it out |
| **SignalP 5.0b** (optional) | its licence does not allow us to distribute it. Academic users can [download it from DTU](https://services.healthtech.dtu.dk/services/SignalP-5.0/) and put it in `functional/inputs/signalp/`. Without it the pipeline still runs, and TargetP predicts signal peptides (class `SP`) |

## Citation and contact

Please cite the underlying tools ([list](https://github.com/danifilho/IWGC_annotation_v3/wiki#citations)).
Contact: **dasilvaf@msu.edu** · [@danifilho](https://github.com/danifilho)
