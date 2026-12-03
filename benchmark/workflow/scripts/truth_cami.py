#!/usr/bin/env python3
"""Exact ground truth for a (subsampled) CAMI II sample from CAMISIM's reads_mapping.tsv.gz.

Every read kept in the subsample is assigned to its source genome; genomes are mapped to
NCBI species via the truth genome table. Species with >= 1 read are positives.
"""
import argparse
import gzip
from collections import defaultdict


def read_tsv(path):
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        return [dict(zip(header, l.rstrip("\n").split("\t"))) for l in fh if l.strip()]


def norm(x):
    x = x.split()[0]
    return x[:-2] if x.endswith("/1") or x.endswith("/2") else x


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fastq", required=True)
    ap.add_argument("--mapping", required=True)
    ap.add_argument("--truth-genomes", required=True)
    ap.add_argument("--sample", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    lens = {}
    with gzip.open(args.fastq, "rt") as fh:
        for i, line in enumerate(fh):
            if i % 4 == 0:
                rid = norm(line[1:])
            elif i % 4 == 1:
                lens[rid] = len(line) - 1
    g2sp, names, glen = {}, {}, {}
    for r in read_tsv(args.truth_genomes):
        otu = r["source"].split(":")[1]
        g2sp[otu] = r["species_taxid"]
        names[r["species_taxid"]] = r["species_name"]
    reads, bases = defaultdict(int), defaultdict(int)
    copies = defaultdict(float)
    gbases = defaultdict(int)
    with gzip.open(args.mapping, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            rid = norm(f[0])
            if rid in lens:
                sp = g2sp.get(f[1])
                if sp is None:
                    continue
                reads[sp] += 1
                bases[sp] += lens[rid]
                gbases[f[1]] += lens[rid]
    tot_b = sum(bases.values()) or 1
    with open(args.out, "w") as out:
        out.write("sample\tspecies_taxid\tspecies_name\texpected\treads\tbases\tabund_seq\tabund_genome\tlabel\n")
        for sp in sorted(reads, key=lambda s: -bases[s]):
            out.write(f"{args.sample}\t{sp}\t{names.get(sp, '')}\t1\t{reads[sp]}\t{bases[sp]}\t{bases[sp] / tot_b:.6g}\tNA\tpositive\n")
    with open(args.out.replace(".tsv", ".summary.tsv"), "w") as out:
        out.write("sample\ttotal_bases\tassigned_bases\tunassigned_fraction\n")
        tb = sum(lens.values())
        out.write(f"{args.sample}\t{tb}\t{tot_b}\t{1 - tot_b / max(tb, 1):.4f}\n")


if __name__ == "__main__":
    main()
