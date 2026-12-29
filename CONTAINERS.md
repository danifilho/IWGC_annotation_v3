# Container images

Public images are pulled from their original source by `setup.sh`, fixed by digest, so everybody gets exactly the same files. We host no images.

| Image | Version (tag) | Used for | Digest |
|---|---|---|---|
| `biocorecrg/debian-perlbrew` | buster | TargetP, SignalP | `sha256:bf58be6f2f185a10ce446c9a8a37289ae23018d027b2fd73c52e1566d2664bbb` |
| `ezlabgva/busco` | v5.8.2_cv1 | BUSCO (OrthoDB 10 lineages) | `sha256:b5d9debf1cda84c9f388a36e14a8553a7750ec2c2efaca41778e431600be1629` |
| `ezlabgva/busco` | v6.1.0_cv2 | BUSCO (OrthoDB 12 lineages) | `sha256:d0d71a43ef4694b44cd5b9a20a9aa93e950bbe8355729c7f442219bf1b091017` |
| `gglyptodon/helixer-docker` | helixer_v0.3.7_cuda_12.2.2-cudnn8_1 | Helixer (optional) | `sha256:ed798e8470876a7ed237c3727bd5df40acd602ceadcb3a9c4e0bfecfca5e648e` |
| `interpro/interproscan` | 5.77-108.0 | InterProScan | `sha256:e9483dc0f22c6da38043ee05d35cc7e5b895c3386fa21d7895b97658e9a7fcf6` |
| `quay.io/biocontainers/agat` | 1.4.0--pl5321hdfd78af_0 | AGAT, longest isoform | `sha256:00cc547aaf4b0e9d91a68c70044d4d34b074980485a2bd7c449b35e5deea49a1` |
| `quay.io/biocontainers/bedtools` | 2.31.1--h13024bc_3 | soft-masking | `sha256:ffcd7aa5cd028e8156b8412cc4c88e4f7c4bfa44c4da24ac2737f82116940559` |
| `quay.io/biocontainers/feelnc` | 0.2--pl526_0 | lncRNAs (optional) | `sha256:80753a45c717c2b2d1dededfe2732baa3cea54b12e8a73d1f48542bdef8480fd` |
| `quay.io/biocontainers/gffread` | 0.12.7--h077b44d_6 | protein and CDS sequences | `sha256:f603c5f4c8fff454ab282e917068d91060794e1daa798cbde0c125ade72f189d` |
| `quay.io/biocontainers/hmmer` | 3.3--he1b5a44_0 | Pfam | `sha256:af0e8cc56d080e9cc6ce877f5bca8df5c3fb6b479242999f3c04be6cf959f831` |
| `quay.io/biocontainers/infernal` | 1.1.5--pl5321h031d066_2 | Rfam ncRNAs (optional) | `sha256:96b4eeaf9b96abbfecde16e5b0aa0d323bbd7db38b70341590f2253c7ab4c8ae` |
| `quay.io/biocontainers/mmseqs2` | 13.45111--h95f258a_1 | protein searches | `sha256:469669da0f218c3e5bfb2681c0815a8b16b468b73f0ba902de5ad50b10103644` |
| `quay.io/biocontainers/pybarrnap` | 0.5.1--pyhdfd78af_0 | rRNAs (optional) | `sha256:e89130dd359b71f5f32a5c47bae1988f2edc36422b9176c8dba7b2d97e2fc6e5` |
| `quay.io/biocontainers/samtools` | 1.19.2--h50ea8bc_1 | FASTA index, functional | `sha256:9cd15e719101ae8808e4c3f152cca2bf06f9e1ad8551ed43c1e626cb6afdaa02` |
| `quay.io/biocontainers/stringtie` | 3.0.3--h29c0135_0 | transcripts for lncRNAs (optional) | `sha256:221523fd04f7ffaf76e78617cbb6069e002ee0f16b0068c3033e4bb0869014ee` |
| `quay.io/biocontainers/trnascan-se` | 2.0.12--pl5321h031d066_0 | tRNAs (optional) | `sha256:ca31ec2230bb4666af9cc9d2345f6e4de8774240350ee5df349b6e45bf36706b` |
| `staphb/minimap2` | 2.26 | Iso-Seq alignment | `sha256:d55a610b5d299e3b0c1cf8adee9ca8fb0336dfb970b1bff16b477fab19750076` |
| `staphb/samtools` | 1.19 | BAM files, structural | `sha256:cb21b9d0909f26173d8bae50598a5c24e4027ed0e8d5f978be1fb9da73e6a366` |
| `teambraker/braker3` | isoseq | BRAKER3 with Iso-Seq | `sha256:e2d0bd1f4cc721198136cec50177076263e3f502b9ea64d728813e32c80bbeb8` |
| `teambraker/braker3` | v3.1.1 | BRAKER3; TSEBRA and UTR steps | `sha256:b85b1358f2f2f5003a60ee897c77f5db251f4d66bdb531b78581b060fe7e4c74` |

`biocorecrg/debian-perlbrew` is a plain Debian with Perl. TargetP and SignalP are ready-made Linux programs, not images: they run inside it from `functional/tools/`.

| Program | Source |
|---|---|
| TargetP 2.0 | downloaded from its [authors' repository](https://github.com/JJAlmagro/TargetP-2.0), checked by `sha256:e3767a5b674233be6d19b7f8f67826c096ccdec16d607329a6eb758055142cfe` |
| SignalP 5.0b (optional) | your own copy; it may not be shared |

## Built by `setup.sh` on your machine

No ready image does the job, so these come from a recipe in this repository on top of a public base image, also fixed by digest.

| Image | Recipe | Why |
|---|---|---|
| `EDTA.sif` (EDTA 1.9.6) | `structural/containers/EDTA_1.9.6.def` | the public Biocontainers image plus GNU grep, sed, gawk and findutils: EDTA fails with the grep of that image |
| `multiloc2_v3.img` (MultiLoc2) | `functional/containers/multiloc2.def` | MultiLoc2 from [NDHall/MultiLoc2-1](https://github.com/NDHall/MultiLoc2-1), commit `9e03855`, with LIBSVM 3.24 and BLAST+ 2.9.0 |

## BRAKER4

BRAKER4 pulls its own images. They are set by tag in the BRAKER4 commit that `setup.sh` installs (`6a5ee16`): see `rules/common.smk` in [that commit](https://github.com/Gaius-Augustus/BRAKER4/tree/6a5ee16591a0a15872aa838d9dee68e54f614ee0).

Licences: see [the README](README.md#licences-of-the-tools).
