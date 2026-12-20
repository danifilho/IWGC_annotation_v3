#!/usr/bin/env python3
"""Find the inputs of the structural module for setup.sh.

Each input is taken from, in this order:
  1. a setup.sh option (--genome FILE, ...);
  2. structural/config.yaml (fasta_file, protein_files, ...): a path in inputs/,
     or an absolute path anywhere;
  3. its folder in structural/inputs/ (genome/, softmasked/, proteins/, isoseq/,
     rnaseq/).
A file outside inputs/ is hard-linked into its folder; across file systems it
is symlinked and the folder of its target is added to extra_binds.

Prints what was found. With --apply it also links/decompresses the files and
writes a shell file (--out) for setup.sh: variables plus the SET array of
config.yaml keys. Exit 2 when a required input is missing or ambiguous.
"""
import argparse, gzip, os, re, shlex, shutil, sys
import yaml

FASTA = (".fa", ".fasta", ".fna", ".fas", ".faa")
READS = (".bam", ".fa", ".fasta", ".fq", ".fastq")
FOLDERS = {"genome": "genome", "softmasked": "softmasked", "proteins": "proteins",
           "isoseq": "isoseq", "rnaseq": "rnaseq"}


def strip_gz(name):
    return name[:-3] if name.endswith(".gz") else name


def has_ext(name, exts):
    return strip_gz(name.lower()).endswith(exts)


class Finder:
    def __init__(self, module, apply):
        self.mod = os.path.realpath(module)
        self.inp = os.path.join(self.mod, "inputs")
        self.apply = apply
        self.binds, self.errors, self.notes = [], [], []

    def rel(self, path):
        return os.path.relpath(path, self.inp)

    def bind_if_outside(self, path):
        real = os.path.realpath(path)
        if not real.startswith(self.mod + os.sep):
            d = os.path.dirname(real)
            if d not in self.binds:
                self.binds.append(d)

    def place(self, src, sub):
        """src anywhere -> inputs/<sub>/<name> (hard link; symlink + bind across
        file systems); a file already in inputs/ stays where it is."""
        src = os.path.abspath(src)
        if src.startswith(self.inp + os.sep):
            return src
        dst = os.path.join(self.inp, sub, os.path.basename(src))
        here = self.inp if os.path.isdir(self.inp) else self.mod
        same_fs = os.stat(src).st_dev == os.stat(here).st_dev
        if self.apply and not os.path.lexists(dst):
            os.makedirs(os.path.dirname(dst), exist_ok=True)
            try:
                os.link(src, dst)
            except OSError:
                os.symlink(os.path.realpath(src), dst)
                same_fs = False
        if not same_fs or os.path.islink(dst):
            self.bind_if_outside(src)
        return dst

    def gunzip(self, path, what):
        """A gzipped FASTA is decompressed next to itself (EDTA/BRAKER need plain FASTA)."""
        if not path.endswith(".gz"):
            return path
        out = path[:-3]
        if self.apply and not os.path.exists(out):
            with gzip.open(path, "rb") as fi, open(out + ".part", "wb") as fo:
                shutil.copyfileobj(fi, fo)
            os.rename(out + ".part", out)
        self.notes.append(f"{what}: {os.path.basename(path)} is decompressed to {os.path.basename(out)}")
        return out

    def scan(self, sub, exts):
        d = os.path.join(self.inp, sub)
        if not os.path.isdir(d):
            return []
        names = sorted(n for n in os.listdir(d) if not n.startswith(".") and has_ext(n, exts)
                       and not n.endswith((".fai", ".bai", ".pbi")))
        # a file and its decompressed copy: keep the decompressed one
        names = [n for n in names if not (n.endswith(".gz") and n[:-3] in names)]
        return [os.path.join(d, n) for n in names]

    def from_config(self, value, what):
        """config value: path in inputs/ or absolute path; None if empty."""
        if not value:
            return None
        p = value if os.path.isabs(value) else os.path.join(self.inp, value)
        if not os.path.exists(p):
            self.errors.append(f"{what}: {value} (config.yaml) does not exist"
                               + ("" if os.path.isabs(value) else f" in {self.inp}"))
            return None
        return p

    def one_file(self, flag, cfg_value, sub, exts, what, required, gunzip=False):
        if flag:
            if not os.path.exists(flag):
                self.errors.append(f"{what}: {flag} does not exist")
                return None
            p, how = self.place(flag, sub), "option"
        else:
            p, how = self.from_config(cfg_value, what), "config.yaml"
            if p is None and not cfg_value:
                found, how = self.scan(sub, exts), f"inputs/{sub}/"
                if len(found) > 1:
                    self.errors.append(f"{what}: {len(found)} files in inputs/{sub}/ "
                                       f"({', '.join(os.path.basename(f) for f in found)}): keep one, "
                                       f"or set it in config.yaml / with the option")
                    return None
                p = found[0] if found else None
            elif p is not None and os.path.isabs(cfg_value):
                p = self.place(p, sub)
        if p is None:
            if required and not any(what in e for e in self.errors):
                self.errors.append(f"{what}: not found. Put it in structural/inputs/{sub}/, "
                                   f"or set it in structural/config.yaml, or give the setup.sh option")
            return None
        if os.path.islink(p) or not os.path.realpath(p).startswith(self.mod + os.sep):
            self.bind_if_outside(p)
        if gunzip:
            p = self.gunzip(p, what)
        return (p, how)


def fasta_kind(path, n=200):
    """'dna' or 'protein' from the first lines of a FASTA."""
    op = gzip.open if path.endswith(".gz") else open
    seq = ""
    try:
        with op(path, "rt") as fh:
            for line in fh:
                if not line.startswith(">"):
                    seq += line.strip().upper()
                if len(seq) > 5000:
                    break
    except OSError:
        return "?"
    if not seq:
        return "?"
    dna = sum(seq.count(c) for c in "ACGTN")
    return "dna" if dna / len(seq) > 0.9 else "protein"


def fasta_size(path):
    if path.endswith(".gz") or not os.path.exists(path):
        return None
    fai = path + ".fai"
    if os.path.exists(fai):
        return sum(int(l.split("\t")[1]) for l in open(fai))
    return os.path.getsize(path)   # approximate (bytes)


def rnaseq_pairs(d):
    """Paired files in d -> (r1 pattern, r2 pattern, libraries)."""
    files = set(os.listdir(d))
    pats = {}
    for f in sorted(files):
        if not has_ext(f, (".fq", ".fastq")):
            continue
        for a, b in (("_R1", "_R2"), (".R1", ".R2"), ("_1.", "_2.")):
            i = f.rfind(a)
            if i > 0 and f[:i] + b + f[i + len(a):] in files:
                pats.setdefault(("{lib}" + a + f[i + len(a):], "{lib}" + b + f[i + len(a):]), []).append(f[:i])
                break
    return pats


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--module", required=True)
    ap.add_argument("--genome"); ap.add_argument("--softmasked"); ap.add_argument("--isoseq")
    ap.add_argument("--proteins", nargs="*", default=[])
    ap.add_argument("--rnaseq-dir"); ap.add_argument("--rnaseq-r1"); ap.add_argument("--rnaseq-r2")
    ap.add_argument("--species"); ap.add_argument("--predictor"); ap.add_argument("--busco-lineage")
    ap.add_argument("--opt", action="append", default=[], help="option=true|false from setup.sh flags")
    ap.add_argument("--apply", action="store_true")
    ap.add_argument("--out")
    a = ap.parse_args()

    F = Finder(a.module, a.apply)
    cfg = yaml.safe_load(open(os.path.join(F.mod, "config.yaml"))) or {}
    rows = []   # (input, value, where from)

    # species
    sp = a.species or (cfg.get("species_abbreviation") or "")
    if not sp:
        F.errors.append("species code: set species_abbreviation in structural/config.yaml or give --species (e.g. AmaPa)")
    elif not re.fullmatch(r"[A-Za-z0-9]+", sp):
        F.errors.append(f"species code {sp!r}: letters and digits only")
    rows.append(("Species code", sp or "-", "option" if a.species else "config.yaml"))

    # genome (required) and soft-masked genome (optional)
    g = F.one_file(a.genome, cfg.get("fasta_file"), "genome", FASTA, "genome", True, gunzip=True)
    if g:
        kind = fasta_kind(g[0])
        if kind == "protein":
            F.errors.append(f"genome: {os.path.basename(g[0])} looks like a protein FASTA")
        size = fasta_size(g[0])
        rows.append(("Genome", F.rel(g[0]) + (f"  ({size / 1e6:,.0f} Mb)" if size else ""), g[1]))
    sm = F.one_file(a.softmasked, cfg.get("softmasked_genome"), "softmasked", FASTA, "soft-masked genome",
                    False, gunzip=True)
    rows.append(("Soft-masked genome", (F.rel(sm[0]) + "  -> EDTA is skipped") if sm else "-  -> EDTA masks the genome",
                 sm[1] if sm else ""))

    # proteins: option, config (without the OrthoDB file setup.sh adds), inputs/proteins/
    prots, how = [], ""
    if a.proteins:
        for p in a.proteins:
            if os.path.exists(p):
                prots.append(F.place(p, "proteins"))
            else:
                F.errors.append(f"proteins: {p} does not exist")
        how = "option"
    elif cfg.get("protein_files"):
        for v in cfg["protein_files"]:
            p = F.from_config(v, "proteins")
            if p:
                prots.append(F.place(p, "proteins") if os.path.isabs(v) else p)
        how = "config.yaml"
    else:
        prots, how = F.scan("proteins", FASTA), "inputs/proteins/"
    for p in prots:
        F.bind_if_outside(p)
    prots = [F.gunzip(p, "proteins") for p in prots]
    for p in prots:
        if fasta_kind(p) == "dna":
            F.errors.append(f"proteins: {os.path.basename(p)} looks like a DNA FASTA")
    odb = [p for p in prots if os.path.basename(p).startswith("Viridiplantae")]
    rel_prots = [F.rel(p) for p in prots]
    rows.append(("Proteins", (", ".join(F.rel(p) for p in prots if p not in odb) or "none of a close relative")
                 + (" + OrthoDB Viridiplantae" if odb else " + OrthoDB Viridiplantae (downloaded)"), how))

    # Iso-Seq (optional)
    iso = F.one_file(a.isoseq, cfg.get("isoseq_reads"), "isoseq", READS, "Iso-Seq reads", False)
    rows.append(("Iso-Seq reads", F.rel(iso[0]) if iso else "-", iso[1] if iso else ""))

    # RNA-seq (optional): a folder of trimmed pairs
    rdir, r1, r2, how = None, a.rnaseq_r1, a.rnaseq_r2, ""
    if a.rnaseq_dir:
        rdir, how = os.path.abspath(a.rnaseq_dir), "option"
    elif cfg.get("rnaseq_dir"):
        v = cfg["rnaseq_dir"]
        rdir, how = (v if os.path.isabs(v) else os.path.join(F.mod, v)), "config.yaml"
        r1, r2 = r1 or cfg.get("rnaseq_r1"), r2 or cfg.get("rnaseq_r2")
    elif os.path.isdir(os.path.join(F.inp, "rnaseq")) and rnaseq_pairs(os.path.join(F.inp, "rnaseq")):
        rdir, how = os.path.join(F.inp, "rnaseq"), "inputs/rnaseq/"
    nlib = 0
    if rdir:
        if not os.path.isdir(rdir):
            F.errors.append(f"RNA-seq: folder {rdir} does not exist")
            rdir = None
        else:
            pats = rnaseq_pairs(rdir)
            if r1 and r2:
                pass
            elif len(pats) == 1:
                (r1, r2), = pats.keys()
            elif not pats:
                F.errors.append(f"RNA-seq: no read pairs (<lib>_R1 / <lib>_R2 .fq.gz) in {rdir}")
            else:
                F.errors.append(f"RNA-seq: pairs with different names in {rdir} "
                                f"({', '.join(k[0] for k in pats)}): set rnaseq_r1 / rnaseq_r2 in config.yaml")
            if r1:
                rx = re.compile("^" + re.escape(r1).replace(re.escape("{lib}"), "(.+)") + "$")
                nlib = sum(1 for f in os.listdir(rdir) if rx.match(f))
            rr = os.path.realpath(rdir)
            if not rr.startswith(F.mod + os.sep) and rr not in F.binds:
                F.binds.append(rr)
            if r1:   # pairs that are symlinks: the folders of their targets too
                for f in os.listdir(rdir):
                    if rx.match(f) or rx.match(f.replace("R2", "R1").replace("_2.", "_1.")):
                        F.bind_if_outside(os.path.join(rdir, f))
    rows.append(("RNA-seq (trimmed pairs)", f"{nlib} libraries in {rdir}  ({r1})" if rdir else "-", how))

    # predictor
    pred = a.predictor or cfg.get("predictor") or ""
    pred_how = "option" if a.predictor else ("config.yaml" if pred else "")
    if not pred:
        pred = "braker4" if (rdir or iso or cfg.get("braker4_results")) else "braker3"
        pred_how = "RNA-seq found" if rdir else ("Iso-Seq found" if iso else "proteins only")
    if pred not in ("braker3", "braker4"):
        F.errors.append(f"predictor must be braker3 or braker4, not {pred!r}")
    if pred == "braker4" and not rdir and not iso and not cfg.get("braker4_results"):
        F.errors.append("predictor braker4 needs trimmed RNA-seq (structural/inputs/rnaseq/ or rnaseq_dir) and/or Iso-Seq reads")
    mode = (" (dual mode: RNA-seq + Iso-Seq)" if rdir and iso else " (IsoSeq mode: Iso-Seq + proteins)" if iso else "") if pred == "braker4" else ""
    rows.append(("Predictor", pred + mode, pred_how))

    # options: setup.sh flags override config.yaml
    flags = dict(o.split("=", 1) for o in a.opt)
    def opt(key):
        v = flags.get(key, cfg.get(key, False))
        return str(v).lower() in ("true", "1", "yes")
    o = {k: opt(k) for k in ("helixer", "add_utrs", "ncrna", "ncrna_lncrna")}
    o["ncrna"] = o["ncrna"] or o["ncrna_lncrna"]
    if o["ncrna_lncrna"] and not iso and not cfg.get("ncrna_transcripts"):
        F.errors.append("ncrna_lncrna needs Iso-Seq reads or ncrna_transcripts (a transcript GTF in inputs/)")
    on = [n for k, n in (("helixer", "Helixer"), ("add_utrs", "UTRs"), ("ncrna", "ncRNA"),
                         ("ncrna_lncrna", "lncRNA")) if o[k]]
    rows.append(("Options", ", ".join(on) or "none (helixer, add_utrs, ncrna: false)",
                 "option/config.yaml" if flags else "config.yaml"))
    lineage = a.busco_lineage or os.path.basename((cfg.get("busco_lineage") or "embryophyta_odb10").rstrip("/"))
    rows.append(("BUSCO lineage", lineage, "option" if a.busco_lineage else "config.yaml"))

    # report
    w = 23
    for name, val, how in rows:
        print(f"  {name:<{w}}  {val}" + (f"   [{how}]" if how else ""))
    for n in F.notes:
        print(f"  note: {n}")
    old = [b for b in (cfg.get("extra_binds") or []) if b]
    binds = old + [b for b in F.binds if b not in old]
    if F.binds:
        print(f"  {'Container binds':<{w}}  {', '.join(binds)}")
    if F.errors:
        sys.stdout.flush()
        print("\nMissing or unclear:", file=sys.stderr)
        for e in F.errors:
            print(f"  - {e}", file=sys.stderr)
        sys.exit(2)

    if a.out:
        q = shlex.quote
        sets = [f"species_abbreviation={sp}", f"predictor={pred}",
                f"fasta_file={F.rel(g[0])}",
                f"softmasked_genome={F.rel(sm[0]) if sm else ''}",
                f"isoseq_reads={F.rel(iso[0]) if iso else ''}",
                "helixer=" + str(o["helixer"]).lower(), "add_utrs=" + str(o["add_utrs"]).lower(),
                "ncrna=" + str(o["ncrna"]).lower(), "ncrna_lncrna=" + str(o["ncrna_lncrna"]).lower()]
        if rdir:
            # quoted: configure.py reads values as YAML, and "{lib}..." would be a mapping
            sets += [f"rnaseq_dir={rdir}", f'rnaseq_r1="{r1}"', f'rnaseq_r2="{r2}"']
        with open(a.out, "w") as fo:
            fo.write(f"SP={q(sp)}\nPREDICTOR={q(pred)}\nLINEAGE={q(lineage)}\n")
            fo.write(f"GENOME_REL={q(F.rel(g[0]))}\n")
            fo.write(f"HAS_ISOSEQ={'true' if iso else 'false'}\nHAS_SOFTMASKED={'true' if sm else 'false'}\n")
            fo.write(f"HAS_RNASEQ={'true' if rdir else 'false'}\n")
            for k, v in (("HELIXER", "helixer"), ("UTRS", "add_utrs"), ("NCRNA", "ncrna"), ("LNCRNA", "ncrna_lncrna")):
                fo.write(f"{k}={str(o[v]).lower()}\n")
            fo.write("PROTEIN_FILES=(" + " ".join(q(p) for p in rel_prots) + ")\n")
            fo.write("HAS_ODB=" + ("true" if odb else "false") + "\n")
            fo.write("BINDS=(" + " ".join(q(b) for b in binds) + ")\n")
            fo.write("SET=(" + " ".join(q(s) for s in sets) + ")\n")


if __name__ == "__main__":
    main()
