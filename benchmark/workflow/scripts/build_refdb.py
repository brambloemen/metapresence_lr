#!/usr/bin/env python3
"""Materialise one scenario of a shared reference database from the genome store.

All tools are built from exactly these files, so they see the same sequences:
  genomes/<gid>.fa      one plain FASTA per genome, contigs renamed <gid>__<n>  (Metapresence, sylph, Metabuli)
  all.fa.gz             concatenation of the above                              (minimap2, KMA, Kraken2)
  genomes.tsv           gid, species_taxid, species_name, role, length, n_contigs
  kaptain_lookup.tsv    KAPTAIN lookup: contig, length, gid, Chromosome|Plasmid, species
  acc2taxid.tsv         Metabuli accession2taxid (contig -> species taxid)
  seqid2taxid.tsv       contig -> species taxid (Kraken2 header tagging)
  genome_files.txt      absolute paths of genomes/*.fa
"""
import argparse
import gzip
import os


def read_tsv(path):
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        return [dict(zip(header, l.rstrip("\n").split("\t"))) for l in fh if l.strip()]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--selection", required=True)
    ap.add_argument("--scenario", required=True)
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args()
    col = f"in_{args.scenario}"
    if args.scenario == "panel":  # all unique truth genomes (competitive truth mapping)
        rows = [dict(r, role="truth") for r in read_tsv(args.selection) if not r.get("alias_of")]
    else:
        rows = [r for r in read_tsv(args.selection) if r.get(col) == "1"]
    gdir = os.path.join(args.outdir, "genomes")
    os.makedirs(gdir, exist_ok=True)
    gtab = open(os.path.join(args.outdir, "genomes.tsv"), "w")
    gtab.write("genome_id\tspecies_taxid\tspecies_name\trole\tlength\tn_contigs\n")
    lookup = open(os.path.join(args.outdir, "kaptain_lookup.tsv"), "w")
    acc = open(os.path.join(args.outdir, "acc2taxid.tsv"), "w")
    acc.write("accession\taccession.version\ttaxid\tgi\n")
    s2t = open(os.path.join(args.outdir, "seqid2taxid.tsv"), "w")
    flist = open(os.path.join(args.outdir, "genome_files.txt"), "w")
    allfa = gzip.open(os.path.join(args.outdir, "all.fa.gz"), "wt", compresslevel=1)
    gi = 1
    for r in rows:
        gid, taxid, sp = r["genome_id"], r["species_taxid"], r["species_name"]
        contigs = []  # (name, length, is_plasmid)
        out_path = os.path.join(gdir, f"{gid}.fa")
        with gzip.open(r["path"], "rt") as fh, open(out_path, "w") as out:
            n = 0
            cur = None
            for line in fh:
                if line.startswith(">"):
                    n += 1
                    name = f"{gid}__{n}"
                    is_pl = "plasmid" in line.lower()
                    contigs.append([name, 0, is_pl])
                    cur = contigs[-1]
                    out.write(f">{name}\n")
                    allfa.write(f">{name}\n")
                else:
                    s = line.strip()
                    if s:
                        cur[1] += len(s)
                        out.write(s + "\n")
                        allfa.write(s + "\n")
        if contigs and all(c[2] for c in contigs):
            contigs[0][2] = False  # KAPTAIN needs at least one chromosome per genome
        for name, length, is_pl in contigs:
            lookup.write(f"{name}\t{length}\t{gid}\t{'Plasmid' if is_pl else 'Chromosome'}\t{sp}\n")
            acc.write(f"{name}\t{name}\t{taxid}\t{gi}\n")
            s2t.write(f"{name}\t{taxid}\n")
            gi += 1
        gtab.write(f"{gid}\t{taxid}\t{sp}\t{r['role']}\t{sum(c[1] for c in contigs)}\t{len(contigs)}\n")
        flist.write(os.path.abspath(out_path) + "\n")
    for f in (gtab, lookup, acc, s2t, flist, allfa):
        f.close()


if __name__ == "__main__":
    main()
