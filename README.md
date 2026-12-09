# IWGC Genome Annotation Pipeline v3

Structural and functional genome annotation for the **International Weed Genomics Consortium (IWGC)**, built with Snakemake and Singularity. It runs on any Linux machine or SLURM cluster (developed on MSU ICER HPCC).

| Module | What it does | Main outputs |
|---|---|---|
| **Pre-processing** (`pre_processing_IWGC.py`, BRAKER4 only) | trim Illumina RNA-seq: FastQC → fastp → FastQC → MultiQC | trimmed read pairs, QC reports |
| **Structural** | **EDTA** TE annotation → bedtools soft-mask → **BRAKER3** with proteins + **PacBio Iso-Seq** reads, or **BRAKER4** with proteins + trimmed **Illumina RNA-seq** (+ optional Iso-Seq, dual mode) → optional **Helixer** genes at loci BRAKER missed → GFF3 with IWGC gene IDs (+ optional UTRs) → BUSCO; optional ncRNA genes (tRNAscan-SE, barrnap, Infernal/Rfam, FEELnc) in a second GFF3 | `<SP>.v3.gff3`, proteins, CDS, BUSCO (+ `<SP>.v3.with_ncRNA.gff3`) |
| **Functional** | MMseqs2 (NCBI, UniRef50, herbicide resistance), InterProScan, Pfam, SignalP/TargetP, MultiLoc2 | `functional_annotation.tsv`, IWGC-format `<SP>.functional.gff3` |

On *Phalaris minor* (4.9 Gb, allotetraploid), BRAKER3 reached the same BUSCO completeness as the earlier MAKER pipeline (**95.9 % vs 96.1 %**) in **~11 h instead of ~5 days**.

📖 **Full documentation: [Wiki](https://github.com/danifilho/IWGC_annotation_v3/wiki)**. It covers every step, every config key, the [functional GFF3 format](https://github.com/danifilho/IWGC_annotation_v3/wiki/Functional-GFF3), [troubleshooting](https://github.com/danifilho/IWGC_annotation_v3/wiki/Troubleshooting) and the [*P. minor* results](https://github.com/danifilho/IWGC_annotation_v3/wiki/Phalaris-minor-Case-Study).

---

## 1. What you need

- **Linux** with **conda** ([Miniforge](https://github.com/conda-forge/miniforge)), **Singularity or Apptainer**, git and wget/curl. A SLURM cluster is optional: everything also runs on one machine.
- **Hardware** (examples): *A. palmeri* (384 Mb) on 64 CPUs / 250 GB RAM; *P. minor* (4.9 Gb) structural on 64 CPUs / 400 GB. A 15 Mb chromosome runs on 32 CPUs / 128 GB.
- **Your inputs:** the genome FASTA (simple headers), proteins of a close relative, and the RNA-seq evidence: trimmed Illumina pairs (BRAKER4; trim them with `preprocessing/`) and/or PacBio Iso-Seq FLNC reads.
- **The two IWGC functional databases** (NCBI protein set `GenomesDatabase.v1`, repaired, and the herbicide-resistance set). They are not public; lab members find them in `Weed_lab/software/IWGC_functional_databases/`. Everything else is public and downloaded by `setup.sh`.

## 2. Set up a project

```bash
git clone https://github.com/danifilho/IWGC_annotation_v3.git
cd IWGC_annotation_v3
./setup.sh --project /path/to/MySp_v3 --species MySp \
    --genome genome.fasta --proteins close_relative_proteins.fa \
    --rnaseq-dir /path/to/rnaseq/trimmed \
    --isoseq sample.flnc.bam \
    --helixer --utrs --busco-lineage eudicots_odb10 \
    --iwgc-db /path/to/IWGC_functional_databases
```

`setup.sh` creates `MySp_v3/structural/` and `MySp_v3/functional/` and fills them:
- the conda environment `iwgc` (`environment.yml`);
- the container images; EDTA is built from `structural/containers/EDTA_1.9.6.def`, which needs `--fakeroot`;
- OrthoDB Viridiplantae, the BUSCO lineage and the Helixer model;
- UniRef50, Pfam-A and the InterProScan data (large downloads);
- for BRAKER4, its workflow and environment;
- both `config.yaml` files, set for this machine.

It ends with a dry run of both modules and a list of anything still missing.

- On a **SLURM cluster**, add `--executor slurm --slurm-account <acct> --slurm-partition <part>`, plus `--slurm-gpu-partition <gpu>` for Helixer on a GPU. Each step then becomes its own SLURM job.
- `--ncrna` also writes a GFF3 with ncRNA genes (tRNA, rRNA, snRNA, snoRNA, miRNA precursors, ...), using the tools of BRAKER4's `run_ncrna`; `--lncrna` adds FEELnc lncRNAs. The standard GFF3 does not change.
- `--cores N` limits a local run.
- `--images-from DIR` and `--databases-from DIR` reuse images and databases you already have.
- Without `--rnaseq-dir`, the predictor is BRAKER3: proteins plus optional Iso-Seq.

All options: `./setup.sh --help`. All config keys: [Configuration](https://github.com/danifilho/IWGC_annotation_v3/wiki/Configuration). The manual setup, image list and database downloads are on [Installation and setup](https://github.com/danifilho/IWGC_annotation_v3/wiki/Installation-and-Setup).

> Every file the containers read must be a **real file or a hard link inside the module folder**, or in a folder listed in `extra_binds`. `setup.sh` places the inputs this way.

## 3. Run

```bash
cd /path/to/MySp_v3/structural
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
| `functional/functional_outputs/functional_annotation.tsv` | one row per protein: position, NCBI / UniRef50 / herbicide-resistance hits, InterPro, GO, Pfam, SignalP/TargetP, MultiLoc2 |
| `functional/functional_outputs/<SP>.functional.gff3` | **release GFF3**: structure + `Dbxref`, `Ontology_term`, `Note` per gene ([format](https://github.com/danifilho/IWGC_annotation_v3/wiki/Functional-GFF3)) |

Every output: [Running and outputs](https://github.com/danifilho/IWGC_annotation_v3/wiki/Running-and-Outputs). Example results for *P. minor*: [`results/PhaMi/`](results/PhaMi/).

## 5. Repository layout

```
setup.sh         prepares a project (environment, images, databases, configs)
environment.yml  conda environment (Snakemake + helpers)
common/          run.sh (copied into each module), configure.py (config editing)
preprocessing/   pre_processing_IWGC.py (RNA-seq trimming), pre_processing_IWGC.sb
structural/      Snakefile, config.yaml, scripts/, containers/ (EDTA recipe), patches/
functional/      Snakefile, config.yaml, scripts/
results/PhaMi/   example outputs (GFF3, TSV, BUSCO, comparisons)
```

## Citation and contact

Please cite the underlying tools ([list](https://github.com/danifilho/IWGC_annotation_v3/wiki#citations)).
Contact: **dasilvaf@msu.edu** · [@danifilho](https://github.com/danifilho)
