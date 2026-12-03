#!/usr/bin/env python3
"""Empirical ground truth for a MicroBench sample from competitive mapping.

Reads are mapped (minimap2, primary only) against the panel of ALL truth genomes of the
family (Zymo D6322/D6331/D6332 + 15 monocultures). A read counts for a genome when its
primary alignment has MAPQ >= min_mapq and covers >= min_frac of the read.

Labels per species:
  positive      expected (composition / monoculture / mixture member) and >= 1 read
  undetectable  expected but no read in this (sub)sample -> excluded from recall
  ambiguous     not expected but >= ambiguous_min_reads reads (barcode crosstalk,
                contamination) -> excluded from FP counting
Species absent from this table are negatives.
"""
import argparse
import gzip
from collections import defaultdict


def read_tsv(path):
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        return [dict(zip(header, l.rstrip("\n").split("\t"))) for l in fh if l.strip()]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--paf", required=True)
    ap.add_argument("--panel", required=True, help="genomes.tsv of the truth panel")
    ap.add_argument("--expected", nargs="+", required=True, help="expected species taxids")
    ap.add_argument("--sample", required=True)
    ap.add_argument("--fastq", required=True, help="sample reads (to count total bases)")
    ap.add_argument("--min-mapq", type=int, default=20)
    ap.add_argument("--min-frac", type=float, default=0.5)
    ap.add_argument("--ambiguous-min-reads", type=int, default=5)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    total_bases = 0
    with gzip.open(args.fastq, "rt") as fh:
        for i, line in enumerate(fh):
            if i % 4 == 1:
                total_bases += len(line) - 1
    panel = {r["genome_id"]: r for r in read_tsv(args.panel)}
    names = {r["species_taxid"]: r["species_name"] for r in panel.values()}
    reads, bases, copies = defaultdict(int), defaultdict(int), defaultdict(float)
    seen = set()
    with gzip.open(args.paf, "rt") as fh:
        for line in fh:
            f = line.split("\t")
            if "tp:A:P" not in line:
                continue
            q, qlen, qs, qe, tname, mapq = f[0], int(f[1]), int(f[2]), int(f[3]), f[5], int(f[11])
            if q in seen or mapq < args.min_mapq or (qe - qs) < args.min_frac * qlen:
                continue
            seen.add(q)
            gid = tname.split("__")[0]
            sp = panel[gid]["species_taxid"]
            reads[sp] += 1
            bases[sp] += qlen
            copies[sp] += qlen / float(panel[gid]["length"])
    expected = set(args.expected)
    tot_b = sum(bases.values()) or 1
    tot_c = sum(copies.values()) or 1
    with open(args.out, "w") as out:
        out.write("sample\tspecies_taxid\tspecies_name\texpected\treads\tbases\tabund_seq\tabund_genome\tlabel\n")
        for sp in sorted(set(reads) | expected, key=lambda s: -bases.get(s, 0)):
            if sp in expected:
                label = "positive" if reads.get(sp, 0) > 0 else "undetectable"
            elif reads[sp] >= args.ambiguous_min_reads:
                label = "ambiguous"
            else:
                continue
            out.write(f"{args.sample}\t{sp}\t{names.get(sp, '')}\t{int(sp in expected)}\t{reads.get(sp, 0)}\t"
                      f"{bases.get(sp, 0)}\t{bases.get(sp, 0) / tot_b:.6g}\t{copies.get(sp, 0) / tot_c:.6g}\t{label}\n")
    with open(args.out.replace(".tsv", ".summary.tsv"), "w") as out:
        out.write("sample\ttotal_bases\tassigned_bases\tunassigned_fraction\n")
        out.write(f"{args.sample}\t{total_bases}\t{tot_b}\t{1 - tot_b / max(total_bases, 1):.4f}\n")


if __name__ == "__main__":
    main()
