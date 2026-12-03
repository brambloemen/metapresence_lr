#!/usr/bin/env python3
"""Collect the ground-truth genomes of a dataset family into the genome store.

microbench: Zymo D6322/D6331/D6332 reference genomes (from the Zymo zips) and the
            NCBI assemblies of the 15 MicroBench monocultures.
cami2_gut : CAMI II toy-HMP source genomes present (abundance > 0) in the selected samples.

Writes <out_tsv> with one row per unique genome:
genome_id  species_taxid  species_name  source  path  url  alias_of
"""
import argparse
import gzip
import hashlib
import os
import re
import sys
import zipfile

sys.path.insert(0, os.path.dirname(__file__))
from taxonomy import Taxonomy  # noqa: E402


def sanitize(x):
    return re.sub(r"[^A-Za-z0-9_]", "_", x)


def read_tsv(path):
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        return [dict(zip(header, l.rstrip("\n").split("\t"))) for l in fh if l.strip()]


def assembly_index(summaries, wanted):
    """accession -> ftp url of the genomic fna"""
    out = {}
    for s in summaries:
        with open(s) as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                f = line.rstrip("\n").split("\t")
                if f[0] in wanted:
                    ftp = f[19].replace("ftp://", "https://").rstrip("/")
                    out[f[0]] = f"{ftp}/{os.path.basename(ftp)}_genomic.fna.gz"
    return out


def write_fasta_gz(seq_lines, path):
    """Write lines to gzip; return md5 of the sequence content (headers ignored)."""
    md5 = hashlib.md5()
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with gzip.open(path + ".tmp", "wt", compresslevel=3) as out:
        for line in seq_lines:
            out.write(line)
            if not line.startswith(">"):
                md5.update(line.strip().upper().encode())
    os.replace(path + ".tmp", path)
    return md5.hexdigest()


def microbench(args, tax):
    rows = []
    seen_md5 = {}
    for comp in args.zymo_tables:
        name = os.path.basename(comp).replace(".tsv", "")
        product = name.split("_")[1]
        zpath = os.path.join(args.zymo_dir, f"{product}.refseq.zip")
        z = zipfile.ZipFile(zpath)
        for r in read_tsv(comp):
            gid = r["genome_id"]
            path = os.path.join(args.store, f"{gid}.fna.gz")
            with z.open(r["zip_member"]) as fh:
                lines = (l.decode() for l in fh)
                md5 = write_fasta_gz(lines, path)
            alias = seen_md5.get(md5, "")
            if not alias:
                seen_md5[md5] = gid
            rows.append(dict(genome_id=gid, species_taxid=tax.resolve(r["species_taxid"]),
                             species_name=r["species_name"], source=f"zymo:{product}",
                             path=path, url="", alias_of=alias, strain=r["strain"]))
    monos = read_tsv(args.monocultures)
    urls = assembly_index(args.assembly_summaries, {m["assembly"] for m in monos})
    for m in monos:
        gid = sanitize(m["assembly"])
        if m["assembly"] not in urls:
            sys.exit(f"assembly {m['assembly']} not found in assembly summaries")
        rows.append(dict(genome_id=gid, species_taxid=tax.resolve(m["species_taxid"]),
                         species_name=m["species_name"], source=f"monoculture:{m['sample']}",
                         path=os.path.join(args.store, f"{gid}.fna.gz"),
                         url=urls[m["assembly"]], alias_of="", strain=m["strain"]))
    return rows


def cami2(args, tax):
    present = set()
    for i in args.cami_samples:
        with open(os.path.join(args.cami_setup, f"abundance{i}.tsv")) as fh:
            for line in fh:
                g, a = line.split()[:2]
                if float(a) > 0:
                    present.add(g)
    gpath = {}
    with open(os.path.join(args.cami_setup, "genome_to_id.tsv")) as fh:
        for line in fh:
            g, p = line.rstrip("\n").split("\t")[:2]
            gpath[g] = os.path.join(args.cami_setup, "source_genomes", os.path.basename(p))
    meta = {r["genome_ID"]: r for r in read_tsv(os.path.join(args.cami_setup, "metadata.tsv"))}
    rows = []
    for g in sorted(present):
        taxid = meta[g]["NCBI_ID"]
        sp = tax.species(taxid)
        if sp is None:
            print(f"warning: no species for {g} taxid {taxid}", file=sys.stderr)
            sp = tax.resolve(taxid) or taxid
        gid = "cami_" + sanitize(g)
        path = os.path.join(args.store, f"{gid}.fna.gz")
        if not os.path.exists(path):
            with open(gpath[g]) as fh:
                write_fasta_gz(fh, path)
        rows.append(dict(genome_id=gid, species_taxid=sp, species_name=tax.name(sp),
                         source=f"cami2:{g}:{os.path.basename(gpath[g])}", path=path, url="", alias_of="",
                         strain=""))
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--family", required=True, choices=["microbench", "cami2_gut"])
    ap.add_argument("--taxdump", required=True)
    ap.add_argument("--store", required=True, help="genome store directory (*.fna.gz)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--zymo-dir")
    ap.add_argument("--zymo-tables", nargs="*", default=[])
    ap.add_argument("--monocultures")
    ap.add_argument("--assembly-summaries", nargs="*", default=[])
    ap.add_argument("--cami-setup")
    ap.add_argument("--cami-samples", nargs="*", default=[])
    args = ap.parse_args()
    tax = Taxonomy(args.taxdump)
    rows = microbench(args, tax) if args.family == "microbench" else cami2(args, tax)
    cols = ["genome_id", "species_taxid", "species_name", "source", "path", "url", "alias_of", "strain"]
    with open(args.out, "w") as out:
        out.write("\t".join(cols) + "\n")
        for r in rows:
            out.write("\t".join(str(r[c]) for c in cols) + "\n")


if __name__ == "__main__":
    main()
