#!/usr/bin/env python3
"""Add ncRNA genes to the final GFF3 -> <SP>.v3.with_ncRNA.gff3.

Inputs are the outputs of the tools of BRAKER4's run_ncrna:
  --trnascan   tRNAscan-SE -E --gff        tRNA (tRNAscan-SE pseudogenes are left out)
  --barrnap    pybarrnap --kingdom euk     rRNA (5S, 5.8S, 18S, 28S)
  --tblout     Infernal cmscan --fmt 2 --tblout against Rfam (--cut_ga, --clanin):
               included hits ("!") that won their clan competition (olp "*" or "^").
               The class comes from the Rfam family type (--rfam-family, Rfam
               family.txt): snRNA, snoRNA, scaRNA, pre_miRNA, rRNA, ribozyme, ...
               Rfam tRNA hits are left out (tRNAscan-SE is the tRNA predictor) and
               so are Cis-reg and Intron families, which are not genes.
  --lncrna     FEELnc *lncRNA.gtf (optional): lnc_RNA, transcripts grouped by gene_id

Filters, in this order:
  1. as BRAKER4: an ncRNA with more than --max-coding-overlap (0.5) of its length
     on exons of the protein-coding genes (either strand) is dropped;
  2. ncRNAs from different tools at the same locus (same strand, more than half
     of the ncRNA covered): the first one is kept, in the order
     barrnap rRNA > tRNAscan-SE tRNA > Infernal > FEELnc lncRNA (BRAKER4's priority).

The protein-coding lines are written unchanged. ncRNA genes get their own IDs,
numbered like the coding genes (+10 across the genome, in genome order) with "n"
in place of "g", and are placed among the coding genes by position (the coding
genes keep their order):
  ncRNA_gene  AmaPaChr01An000010
  tRNA        AmaPaChr01An000010-tRNA-1     (rRNA-1, snoRNA-1, lnc_RNA-1, ...)
  exon        AmaPaChr01An000010-tRNA-1:1
Column 2 names the tool (tRNAscan-SE, barrnap, Infernal, FEELnc).

Usage: add_ncrna.py --gff final.gff3 --fai genome.fai --species SP --trnascan t.gff3
         --barrnap r.gff3 --tblout infernal.tblout --rfam-family family.txt
         [--lncrna lncRNA.gtf] [--max-coding-overlap 0.5] --summary s.tsv > with_ncRNA.gff3
"""
import argparse, bisect, re, sys
from collections import defaultdict, Counter
from urllib.parse import quote


def esc(v):
    # GFF3 column 9 reserved characters
    return quote(str(v), safe=" :/()+-_.'|*[]")


def attrs(s):
    d = {}
    for kv in s.strip().strip(';').split(';'):
        if '=' in kv:
            k, v = kv.split('=', 1)
            d[k.strip()] = v.strip()
    return d


class Intervals:
    """Merged intervals per sequence, for covered-length queries."""
    def __init__(self):
        self.raw = defaultdict(list)

    def add(self, seq, a, b):
        self.raw[seq].append((a, b))

    def build(self):
        self.iv = {}
        for seq, lst in self.raw.items():
            lst.sort()
            out = []
            for a, b in lst:
                if out and a <= out[-1][1] + 1:
                    out[-1][1] = max(out[-1][1], b)
                else:
                    out.append([a, b])
            self.iv[seq] = (out, [x[0] for x in out])
        return self

    def covered(self, seq, a, b):
        if seq not in self.iv:
            return 0
        out, starts = self.iv[seq]
        i = max(bisect.bisect_right(starts, b) - 1, 0)
        n = 0
        while i >= 0 and i < len(out):
            x, y = out[i]
            if y < a:
                break
            if x <= b:
                n += max(0, min(b, y) - max(a, x) + 1)
            i -= 1
        return n


def rfam_classes(path):
    """Rfam family.txt (database_files): accession -> (class or None, type string)."""
    cls = {}
    for line in open(path, encoding='latin-1'):
        f = line.rstrip('\n').split('\t')
        if len(f) < 19 or not f[0].startswith('RF'):
            continue
        t = f[18]
        tl = t.lower()
        if not t.startswith('Gene'):
            c = None                     # Cis-reg, Intron, ...: not genes
        elif 'trna' in tl:
            c = 'tRNA_rfam'              # tRNAscan-SE predicts the tRNAs
        elif 'rrna' in tl:
            c = 'rRNA'
        elif 'scarna' in tl:
            c = 'scaRNA'
        elif 'snorna' in tl:
            c = 'snoRNA'
        elif 'snrna' in tl:
            c = 'snRNA'
        elif 'mirna' in tl:
            c = 'pre_miRNA'
        elif 'lncrna' in tl:
            c = 'lnc_RNA'
        elif 'ribozyme' in tl:
            c = 'ribozyme'
        elif 'antisense' in tl:
            c = 'antisense_RNA'
        elif 'srp' in tl:
            c = 'SRP_RNA'
        else:
            c = 'ncRNA'
        cls[f[0]] = (c, t, f[1], f[3])
    return cls


def read_trnascan(path, stats):
    """tRNAscan-SE --gff: tRNA (or pseudogene) parents + exon children."""
    feats, exons = {}, defaultdict(list)
    for line in open(path):
        if line.startswith('#') or not line.strip():
            continue
        f = line.rstrip('\n').split('\t')
        a = attrs(f[8])
        if f[2] == 'exon':
            exons[a.get('Parent')].append((int(f[3]), int(f[4])))
        else:
            feats[a['ID']] = (f, a)
    out = []
    for fid, (f, a) in feats.items():
        if f[2] != 'tRNA' or 'pseudo' in a.get('gene_biotype', '') or a.get('pseudo') == 'true':
            stats['tRNAscan-SE pseudogenes (left out)'] += 1
            continue
        iso, ac = a.get('isotype', ''), a.get('anticodon', '')
        name = f"tRNA-{iso}({ac})" if iso else 'tRNA'
        ex = sorted(exons.get(fid) or [(int(f[3]), int(f[4]))])
        extra = {'product': name}
        if ac:
            extra['anticodon'] = ac
        if iso:
            extra['isotype'] = iso
        out.append(dict(seq=f[0], strand=f[6], exons=ex, score=f[5], cls='tRNA', source='tRNAscan-SE',
                        name=name, extra=extra))
    return out


def read_barrnap(path):
    out = []
    for line in open(path):
        if line.startswith('#') or not line.strip():
            continue
        f = line.rstrip('\n').split('\t')
        if len(f) < 9 or f[2] != 'rRNA':
            continue
        a = attrs(f[8])
        name = a.get('Name', 'rRNA')
        extra = {'product': a.get('product', name)}
        for k in ('Dbxref', 'Note'):       # Note: "aligned only N percent" for partial genes
            if k in a:
                extra[k] = a[k]
        out.append(dict(seq=f[0], strand=f[6], exons=[(int(f[3]), int(f[4]))], score=f[5], cls='rRNA',
                        source='barrnap', name=name, extra=extra))
    return out


def read_tblout(path, classes, stats):
    out = []
    for line in open(path):
        if line.startswith('#'):
            continue
        f = line.split()
        if len(f) < 27 or f[18] != '!':
            continue
        if f[19] not in ('*', '^'):   # lost the clan competition to an overlapping hit
            continue
        acc = f[2]
        c, t, rid, desc = classes.get(acc, ('ncRNA', '', f[1], ''))
        if c is None:
            stats[f'Infernal not genes (left out): {t.split(";")[0].strip() or "unknown"}'] += 1
            continue
        if c == 'tRNA_rfam':
            stats['Infernal tRNA (left out, tRNAscan-SE)'] += 1
            continue
        a, b = sorted((int(f[9]), int(f[10])))
        extra = {'product': f[1], 'Dbxref': f'RFAM:{acc}', 'rfam_type': t.strip().rstrip(';'),
                 'evalue': f[17]}
        if f[12] != 'no':
            extra['truncated'] = f[12]
        out.append(dict(seq=f[3], strand=f[11], exons=[(a, b)], score=f[16], cls=c, source='Infernal',
                        name=f[1], extra=extra))
    return out


def read_lncrna(path):
    tx = {}
    for line in open(path):
        if line.startswith('#') or not line.strip():
            continue
        f = line.rstrip('\n').split('\t')
        if len(f) < 9 or f[2] != 'exon':
            continue
        t = re.search(r'transcript_id "([^"]+)"', f[8]).group(1)
        g = re.search(r'gene_id "([^"]+)"', f[8]).group(1)
        r = tx.setdefault(t, dict(seq=f[0], strand=f[6], exons=[], gene=g))
        r['exons'].append((int(f[3]), int(f[4])))
    out = []
    for t, r in tx.items():
        r['exons'].sort()
        out.append(dict(seq=r['seq'], strand=r['strand'], exons=r['exons'], score='.', cls='lnc_RNA',
                        source='FEELnc', name='lncRNA', extra={'feelnc_transcript': t}, group=r['gene']))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--gff', required=True)
    ap.add_argument('--fai', required=True)
    ap.add_argument('--species', required=True)
    ap.add_argument('--trnascan', required=True)
    ap.add_argument('--barrnap', required=True)
    ap.add_argument('--tblout', required=True)
    ap.add_argument('--rfam-family', required=True)
    ap.add_argument('--lncrna')
    ap.add_argument('--max-coding-overlap', type=float, default=0.5)
    ap.add_argument('--summary', required=True)
    o = ap.parse_args()

    order = [l.split('\t')[0] for l in open(o.fai) if l.strip()]
    rank = {c: i for i, c in enumerate(order)}

    # protein-coding gene blocks, kept verbatim; exons for the overlap filter
    header, blocks, coding = [], [], Intervals()
    cur = None
    for line in open(o.gff):
        if line.startswith('#'):
            if cur is None:
                header.append(line)
            continue
        f = line.split('\t')
        if f[2] == 'gene':
            cur = [rank.get(f[0], len(rank)), int(f[3]), int(f[4]), 0, [line]]
            blocks.append(cur)
        else:
            cur[4].append(line)
        if f[2] == 'exon':
            coding.add(f[0], int(f[3]), int(f[4]))
    coding.build()
    n_coding = len(blocks)

    stats = Counter()
    classes = rfam_classes(o.rfam_family)
    # priority order (BRAKER4): rRNA > tRNA > Infernal > lncRNA
    tiers = [read_barrnap(o.barrnap), read_trnascan(o.trnascan, stats), read_tblout(o.tblout, classes, stats)]
    if o.lncrna:
        tiers.append(read_lncrna(o.lncrna))

    kept_iv = {'+': Intervals(), '-': Intervals()}
    kept = []
    tally = defaultdict(Counter)
    for tier in tiers:
        new = []
        for r in tier:
            key = (r['source'], r['cls'])
            tally[key]['predicted'] += 1
            if r['seq'] not in rank:
                tally[key]['unknown sequence'] += 1
                continue
            length = sum(b - a + 1 for a, b in r['exons'])
            cov = sum(coding.covered(r['seq'], a, b) for a, b in r['exons'])
            if cov > o.max_coding_overlap * length:
                tally[key]['dropped: coding exons'] += 1
                continue
            iv = kept_iv.get(r['strand'])
            if iv is not None and hasattr(iv, 'iv'):
                dup = sum(iv.covered(r['seq'], a, b) for a, b in r['exons'])
                if dup > 0.5 * length:
                    tally[key]['dropped: other ncRNA'] += 1
                    continue
            new.append(r)
        # the next tier is compared with every ncRNA kept so far
        for r in new:
            tally[(r['source'], r['cls'])]['kept transcripts'] += 1
            if r['strand'] in kept_iv:
                for a, b in r['exons']:
                    kept_iv[r['strand']].add(r['seq'], a, b)
        for s in kept_iv.values():
            s.build()
        kept.extend(new)

    # genes: one per ncRNA, FEELnc transcripts grouped by their gene_id
    genes = defaultdict(list)
    for i, r in enumerate(kept):
        genes[(r['source'], r['seq'], r['strand'], r.get('group', i))].append(r)
    nc_blocks = []
    for (src, seq, strand, _), txs in genes.items():
        a = min(t['exons'][0][0] for t in txs)
        b = max(t['exons'][-1][1] for t in txs)
        nc_blocks.append([rank[seq], a, b, 1, seq, strand, src, txs])
    nc_blocks.sort(key=lambda x: (x[0], x[1], x[2]))
    counter = 0
    n_genes = Counter()
    for blk in nc_blocks:
        _, a, b, _, seq, strand, src, txs = blk
        counter += 10
        gid = f"{o.species}{seq}n{counter:06d}"
        cls = txs[0]['cls']
        n_genes[(src, cls)] += 1
        lines = [f"{seq}\t{src}\tncRNA_gene\t{a}\t{b}\t.\t{strand}\t.\tID={gid};Name={gid};biotype={cls}\n"]
        txs.sort(key=lambda t: (t['exons'][0][0], t['exons'][-1][1]))
        for k, t in enumerate(txs, 1):
            tid = f"{gid}-{cls}-{k}"
            ex = t['exons']
            extra = ''.join(f";{key}={esc(v)}" for key, v in t['extra'].items())
            lines.append(f"{seq}\t{src}\t{cls}\t{ex[0][0]}\t{ex[-1][1]}\t{t['score']}\t{strand}\t.\t"
                         f"ID={tid};Name={tid};Parent={gid}{extra}\n")
            segs = ex if strand != '-' else ex[::-1]
            for j, (x, y) in enumerate(segs, 1):
                lines.append(f"{seq}\t{src}\texon\t{x}\t{y}\t.\t{strand}\t.\tID={tid}:{j};Parent={tid}\n")
        blk[7] = lines

    # merge: the coding blocks keep their order (gene starts moved by UTRs are not
    # re-sorted); each ncRNA gene goes before the first coding gene that starts after it
    out = sys.stdout
    out.write(''.join(header) if header else '##gff-version 3\n')
    j = 0
    for b in blocks:
        while j < len(nc_blocks) and (nc_blocks[j][0], nc_blocks[j][1]) < (b[0], b[1]):
            out.write(''.join(nc_blocks[j][7])); j += 1
        out.write(''.join(b[4]))
    for blk in nc_blocks[j:]:
        out.write(''.join(blk[7]))

    cols = ['predicted', 'dropped: coding exons', 'dropped: other ncRNA', 'unknown sequence', 'kept transcripts']
    with open(o.summary, 'w') as s:
        s.write('source\tclass\t' + '\t'.join(c.replace(': ', '_').replace(' ', '_') for c in cols) + '\tgenes\n')
        for key in sorted(tally, key=lambda k: (['barrnap', 'tRNAscan-SE', 'Infernal', 'FEELnc'].index(k[0]), k[1])):
            s.write(f"{key[0]}\t{key[1]}\t" + '\t'.join(str(tally[key][c]) for c in cols) + f"\t{n_genes[key]}\n")
        for k, v in sorted(stats.items()):
            s.write(f"# {k}: {v}\n")
    by_cls = Counter()
    for (src, cls), n in n_genes.items():
        by_cls[cls] += n
    sys.stderr.write(f"protein-coding genes={n_coding} ncRNA genes={sum(n_genes.values())} "
                     + ' '.join(f"{c}={n}" for c, n in sorted(by_cls.items())) + '\n')


if __name__ == '__main__':
    main()
