#!/usr/bin/env python3
"""Taxonomy tables for the tools' production databases (HPC mode).

kaptain   KAPTAIN lookup (full_name, length, accession, seq_type, species) -> genome table keyed by accession
          (species taxid from the 'kraken:taxid|<id>' tag in the header, lifted to species with the taxdump),
          plus the one-genome-per-species selection used to build Metapresence's reference from the same DB.
sylph     GTDB metadata (+ NCBI assembly summaries for the fungi DB) -> genome table keyed by accession.
"""
import argparse
import csv
import gzip
import re
import sys

sys.path.insert(0, __import__("os").path.dirname(__file__))
from taxonomy import Taxonomy  # noqa: E402

ACC = re.compile(r"(GC[AF]_\d+\.\d+)")
COLS = ["genome_id", "species_taxid", "species_name", "role", "length", "n_contigs"]


def opener(p):
    return gzip.open(p, "rt") if p.endswith(".gz") else open(p)


def kaptain(args, tax):
    genomes, names_order = {}, []
    with opener(args.lookup) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 5 or f[1] == "length":
                continue
            full, length, acc, stype, sp = f[:5]
            m = re.search(r"kraken:taxid\|(\d+)", full)
            taxid = tax.species(m.group(1)) if m else None
            g = genomes.setdefault(acc, dict(genome_id=acc, species_taxid=taxid or "NA", species_name=sp, role="production",
                                              length=0, n_contigs=0, chrom=0))
            g["length"] += int(length)
            g["n_contigs"] += 1
            g["chrom"] += stype.lower() == "chromosome"
    with open(args.out, "w") as fh:
        fh.write("\t".join(COLS) + "\n")
        for g in genomes.values():
            if g["species_taxid"] != "NA":
                g["species_name"] = tax.name(g["species_taxid"]) or g["species_name"]
            fh.write("\t".join(str(g[c]) for c in COLS) + "\n")
    # one representative per species for Metapresence: fewest contigs, then longest
    best = {}
    for g in genomes.values():
        if g["species_taxid"] == "NA":
            continue
        k = (g["n_contigs"], -g["length"])
        if g["species_taxid"] not in best or k < best[g["species_taxid"]][0]:
            best[g["species_taxid"]] = (k, g["genome_id"])
    with open(args.representatives, "w") as fh:
        for _, acc in best.values():
            fh.write(acc + "\n")
    print(f"{len(genomes)} genomes, {len(best)} species representatives", file=sys.stderr)


def sylph(args, tax):
    rows = {}
    for p in args.gtdb_metadata:
        with opener(p) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                acc = ACC.search(r["accession"]).group(1)
                t = tax.species(r["ncbi_taxid"])
                if t:
                    rows[acc] = t
    for p in args.assembly_summaries:
        with opener(p) as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                f = line.split("\t")
                t = tax.species(f[6]) if len(f) > 7 else None
                if t:
                    rows.setdefault(f[0], t)
    with open(args.out, "w") as fh:
        fh.write("\t".join(COLS) + "\n")
        for acc, t in rows.items():
            fh.write("\t".join([acc, t, tax.name(t) or "", "production", "", ""]) + "\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=["kaptain", "sylph"])
    ap.add_argument("--taxdump", required=True)
    ap.add_argument("--lookup")
    ap.add_argument("--representatives")
    ap.add_argument("--gtdb-metadata", nargs="*", default=[])
    ap.add_argument("--assembly-summaries", nargs="*", default=[])
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    tax = Taxonomy(args.taxdump)
    (kaptain if args.mode == "kaptain" else sylph)(args, tax)


if __name__ == "__main__":
    main()
