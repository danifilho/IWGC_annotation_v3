# Structural inputs

Put each input in its folder. Then run `./setup.sh` from the top of the repository: it finds them, shows what it found and fills in `config.yaml`.

| Folder | What | Needed |
|---|---|---|
| `genome/` | the unmasked genome FASTA, one file (`.fa`, `.fasta`, `.fna`; `.gz` is decompressed). Simple headers (`>Chr01`) | yes |
| `proteins/` | protein FASTA of close relatives, any number of files. OrthoDB Viridiplantae is downloaded and added | recommended |
| `rnaseq/` | trimmed Illumina pairs, `<lib>_R1.fq.gz` + `<lib>_R2.fq.gz` (also `_1`/`_2`). With them the predictor is BRAKER4 | no |
| `isoseq/` | PacBio Iso-Seq FLNC reads, one file (`.bam`, `.fa`, `.fq`, optionally `.gz`) | no |
| `softmasked/` | a genome already soft-masked for repeats, one file: EDTA is skipped | no |

Instead of copying, the files can be hard links or symlinks; setup.sh adds the folders that symlinks point to to `extra_binds`. Or leave the folders empty and write the paths in `structural/config.yaml` (`fasta_file`, `protein_files`, `rnaseq_dir`, `isoseq_reads`, `softmasked_genome`): absolute paths are linked into these folders.
