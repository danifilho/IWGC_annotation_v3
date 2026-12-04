#!/usr/bin/env python3
"""NCBI protein accession -> GeneID for the NCBI best hits (GeneID field of Dbxref).

The NCBI protein FASTA of the pipeline (GenomesDatabase.v1) has no GeneIDs, and
it is older than the current NCBI tables: RefSeq has since replaced many of its
proteins by a new version (XP_002269785.3 -> .4), and gene2refseq lists only the
current version. Each best-hit accession gets, in this order:
  exact     the same accession.version in gene2refseq
  version   the same accession with another version in gene2refseq (same RefSeq
            record, so the same gene: 99.7 % agree with the IWGC v1 GeneIDs)
  previous  the accession:GeneID pair of an older IWGC functional GFF3 (Dbxref of
            the v1 releases, made when those versions were current)
Accessions found in none of them are left out (Dbxref GeneID = LOC number of the
description, else NA).

Usage: geneid_map.py --hits SP_ncbi_best_hit.out --gene2refseq g2r.tsv|- \
           [--previous-gff old.gff ...] > SP_ncbi_geneid.tsv
--gene2refseq: 2 columns (protein accession.version, GeneID), e.g. columns 6 and
2 of NCBI gene2refseq, already filtered or not; '-' = stdin.
Output: accession <TAB> GeneID <TAB> exact|version|previous; summary on stderr.
"""
import argparse, re, sys
from collections import Counter

def base(acc):
    return acc.rsplit('.', 1)[0] if re.search(r'\.\d+$', acc) else acc

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--hits', required=True)
    ap.add_argument('--gene2refseq', required=True)
    ap.add_argument('--previous-gff', nargs='*', default=[])
    a = ap.parse_args()

    hits = sorted({l.split('\t')[1] for l in open(a.hits) if l.count('\t') >= 2})
    bases = {base(h) for h in hits}

    exact, other = {}, {}
    fh = sys.stdin if a.gene2refseq == '-' else open(a.gene2refseq)
    for line in fh:
        f = line.rstrip('\n').split('\t')
        if len(f) < 2 or not f[1].isdigit():
            continue
        acc, gid = f[0], f[1]
        exact.setdefault(acc, gid)
        b = base(acc)
        if b in bases:
            other.setdefault(b, gid)

    prev, prev_base = {}, {}
    for path in a.previous_gff:
        for line in open(path):
            f = line.split('\t')
            if len(f) < 9 or f[2] != 'gene':
                continue
            m = re.search(r'Dbxref=([^;:]+):(\d+):', f[8])
            if m:
                prev.setdefault(m.group(1), m.group(2))
                prev_base.setdefault(base(m.group(1)), m.group(2))

    n = Counter()
    for h in hits:
        b = base(h)
        if h in exact:
            gid, src = exact[h], 'exact'
        elif b in other:
            gid, src = other[b], 'version'
        elif h in prev or b in prev_base:
            gid, src = prev.get(h) or prev_base[b], 'previous'
        else:
            n['none'] += 1
            continue
        n[src] += 1
        print(f"{h}\t{gid}\t{src}")
    sys.stderr.write(f"NCBI best-hit accessions: {len(hits)}  GeneID: exact {n['exact']}, "
                     f"other version {n['version']}, previous GFF3 {n['previous']}, none {n['none']}\n")

if __name__ == '__main__':
    main()
