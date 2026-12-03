#!/usr/bin/env python3
"""Convert each tool's native output into one species-level table.

Output columns (one row per species reported by the tool):
  sample  tool  species_taxid  species_name  score  called  abund_seq  abund_genome  n_reads

score   tool-specific ranking score used for precision-recall curves
called  1 if the tool calls the species present at its default operating point
"""
import argparse
import json
import math
import os
import re
import sys
from collections import defaultdict

COLS = ["sample", "tool", "species_taxid", "species_name", "score", "called", "abund_seq", "abund_genome", "n_reads"]


def read_tsv(path, header=True):
    with open(path) as fh:
        if header:
            h = fh.readline().rstrip("\n").split("\t")
            return [dict(zip(h, l.rstrip("\n").split("\t"))) for l in fh if l.strip()]
        return [l.rstrip("\n").split("\t") for l in fh if l.strip()]


def genome_table(path):
    return {r["genome_id"]: r for r in read_tsv(path)}


def write(rows, out, sample, tool):
    with open(out, "w") as fh:
        fh.write("\t".join(COLS) + "\n")
        for r in sorted(rows, key=lambda r: -float(r["score"])):
            r = dict(r, sample=sample, tool=tool)
            fh.write("\t".join(str(r.get(c, "")) for c in COLS) + "\n")


def normalise(rows, key):
    tot = sum(r[key] for r in rows if r["called"] and r[key] > 0)
    for r in rows:
        r[key] = (r[key] / tot) if (tot and r["called"]) else 0.0


def fnum(x):
    try:
        v = float(x)
        return v if not math.isnan(v) else float("nan")
    except ValueError:
        return float("nan")


# ---------------------------------------------------------------- metapresence
def metapresence_rule(cov, ber, fug1, nreads, p):
    """Presence rule of metapresence.py (unpaired / long-read mode)."""
    if nreads < p["min_reads"]:
        return False
    if cov > p["max_for_fug"]:
        return ber >= p["ber_threshold"]
    return ber >= p["ber_threshold"] and (fug1 >= p["fug_threshold"])


DEFAULT_MP = dict(min_reads=80, ber_threshold=0.8, fug_threshold=0.5, max_for_fug=0.1)


def parse_metapresence(args):
    genomes = genome_table(args.genomes)
    sp_rows = {}
    glevel = []
    for r in read_tsv(args.metrics):
        gid = r["genome"].rsplit(".fa", 1)[0]
        g = genomes[gid]
        cov, ber, fug1, n = fnum(r["coverage"]), fnum(r["BER"]), fnum(r["FUG1"]), int(r["read_count"])
        called = metapresence_rule(cov, ber, fug1, n, DEFAULT_MP)
        # 1-D score: read count, among genomes passing the default BER/FUG part of the rule
        shape_ok = metapresence_rule(cov, ber, fug1, 10**12, DEFAULT_MP)
        score = n if shape_ok else 0
        glevel.append(dict(genome_id=gid, species_taxid=g["species_taxid"], length=r["length"], coverage=cov,
                           breadth=r["breadth"], BER=ber, FUG1=fug1, read_count=n, called=int(called)))
        sp = g["species_taxid"]
        s = sp_rows.setdefault(sp, dict(species_taxid=sp, species_name=g["species_name"], score=0, called=0,
                                         abund_seq=0.0, abund_genome=0.0, n_reads=0))
        s["score"] = max(s["score"], score)
        s["n_reads"] += n
        if called:
            s["called"] = 1
            s["abund_genome"] += cov
            s["abund_seq"] += cov * float(r["length"])
    rows = list(sp_rows.values())
    normalise(rows, "abund_genome")
    normalise(rows, "abund_seq")
    write(rows, args.out, args.sample, args.tool)
    with open(args.out.replace(".tsv", ".genomes.tsv"), "w") as fh:
        cols = ["genome_id", "species_taxid", "length", "coverage", "breadth", "BER", "FUG1", "read_count", "called"]
        fh.write("\t".join(cols) + "\n")
        for g in glevel:
            fh.write("\t".join(str(g[c]) for c in cols) + "\n")


# ---------------------------------------------------------------- KAPTAIN
def parse_kaptain(args):
    genomes = genome_table(args.genomes)
    tab = read_tsv(args.kaptain_table)
    for fdr, info in zip(args.fdrs, args.info):
        thr = json.load(open(info))["closest_threshold"]
        rows = []
        for r in tab:
            g = genomes[r["genome"]]
            ti = fnum(r["Template_Identity"])
            rows.append(dict(species_taxid=g["species_taxid"], species_name=g["species_name"], score=ti,
                             called=int(ti >= thr), abund_seq=fnum(r["bpTotal"]), abund_genome=fnum(r["Template_Depth"]),
                             n_reads=r["Read_Count_Aln"]))
        # one row per species already (KAPTAIN keeps the best genome per species name)
        merged = {}
        for r in rows:
            m = merged.get(r["species_taxid"])
            if m is None or r["score"] > m["score"]:
                merged[r["species_taxid"]] = r
        rows = list(merged.values())
        normalise(rows, "abund_seq")
        normalise(rows, "abund_genome")
        out = args.out.replace("{fdr}", str(fdr))
        write(rows, out, args.sample, f"kaptain_fdr{fdr}")


# ---------------------------------------------------------------- kraken-style reports
def parse_report(args):
    """Kraken2 / Metabuli report: species clade read counts."""
    rows = []
    with open(args.report) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            try:
                clade = int(f[1])
            except ValueError:
                continue  # header line
            rank, taxid, name = f[3].strip(), f[4].strip(), f[5].strip()
            if rank not in ("S", "species"):
                continue
            if clade < 1:
                continue
            rows.append(dict(species_taxid=taxid, species_name=name, score=clade, called=1,
                             abund_seq=float(clade), abund_genome=float("nan"), n_reads=clade))
    if args.taxdump:  # production DBs: lift (possibly outdated) taxids onto the benchmark's taxdump species
        sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
        from taxonomy import Taxonomy
        tax = Taxonomy(args.taxdump)
        merged = {}
        for r in rows:
            sp = tax.species(r["species_taxid"])
            if sp is None:
                continue
            m = merged.setdefault(sp, dict(r, species_taxid=sp, species_name=tax.name(sp), score=0, abund_seq=0.0, n_reads=0))
            m["score"] += r["score"]
            m["n_reads"] += r["n_reads"]
            m["abund_seq"] += r["abund_seq"]
        rows = list(merged.values())
    if args.bracken and os.path.exists(args.bracken) and os.path.getsize(args.bracken):
        br = {r["taxonomy_id"]: float(r["new_est_reads"]) for r in read_tsv(args.bracken)}
        for r in rows:
            r["abund_seq"] = br.get(r["species_taxid"], 0.0)
    normalise(rows, "abund_seq")
    write(rows, args.out, args.sample, args.tool)


# ---------------------------------------------------------------- sylph
def parse_sylph(args):
    genomes = genome_table(args.genomes)

    def load(path):
        out = []
        for r in read_tsv(path):
            gid = os.path.basename(r["Genome_file"]).rsplit(".fa", 1)[0]
            if gid not in genomes:
                m = re.search(r"(GC[AF]_\d+\.\d+)", r["Genome_file"])
                gid = m.group(1) if m else gid
            if gid not in genomes:
                print(f"sylph: no taxonomy for {r['Genome_file']}", file=sys.stderr)
                continue
            out.append((genomes[gid], r))
        return out

    default = load(args.profile)
    permissive = load(args.permissive) if args.permissive else []
    sp = {}
    for g, r in permissive + default:
        s = sp.setdefault(g["species_taxid"], dict(species_taxid=g["species_taxid"], species_name=g["species_name"],
                                                   score=0.0, called=0, abund_seq=0.0, abund_genome=0.0, n_reads=0))
        s["score"] = max(s["score"], fnum(r["Adjusted_ANI"]))
    for g, r in default:
        s = sp[g["species_taxid"]]
        s["called"] = 1
        s["abund_seq"] += fnum(r["Sequence_abundance"])
        s["abund_genome"] += fnum(r["Taxonomic_abundance"])
    rows = list(sp.values())
    normalise(rows, "abund_seq")
    normalise(rows, "abund_genome")
    write(rows, args.out, args.sample, args.tool)


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    a = sub.add_parser("metapresence")
    a.add_argument("--metrics", required=True)
    a.add_argument("--genomes", required=True)
    a = sub.add_parser("kaptain")
    a.add_argument("--kaptain-table", required=True)
    a.add_argument("--info", nargs="+", required=True)
    a.add_argument("--fdrs", nargs="+", required=True)
    a.add_argument("--genomes", required=True)
    a = sub.add_parser("report")
    a.add_argument("--report", required=True)
    a.add_argument("--bracken")
    a.add_argument("--taxdump", help="lift taxids to species of this taxdump (production DBs)")
    a = sub.add_parser("sylph")
    a.add_argument("--profile", required=True)
    a.add_argument("--permissive")
    a.add_argument("--genomes", required=True)
    for p in sub.choices.values():
        p.add_argument("--sample", required=True)
        p.add_argument("--tool", default="")
        p.add_argument("--out", required=True)
    args = ap.parse_args()
    {"metapresence": parse_metapresence, "kaptain": parse_kaptain, "report": parse_report, "sylph": parse_sylph}[args.cmd](args)


if __name__ == "__main__":
    sys.exit(main())
