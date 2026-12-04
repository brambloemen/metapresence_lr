#!/usr/bin/env python3
"""Contamination screen for a real (non-simulated) sample.

The truth tables come from competitive mapping against the TRUTH genomes only, so DNA from an
organism outside the truth set is never identified: a tool that correctly reports a real
contaminant is charged a false positive. This script checks every species that any tool calls
as a false positive at default settings ("candidates"):

  1. Reads are mapped competitively (minimap2, -N 5) to the truth panel PLUS every genome of the
     candidate species in the shared DB, so reads of a true species stay on its own genome.
  2. Reads are assigned as in truth_microbench.py (primary covering >= 50% of the read, MAPQ >= 20
     or all secondaries on the same species).
  3. Per candidate: assigned reads, median minimizer match fraction (PAF column 10 / column 11;
     minimap2 runs without -c, so column 10 is estimated from k-mer seed hits) converted to an
     approximate sequence identity est_identity = frac ** (1/k) (k = 15 for map-ont), breadth of its
     best genome and BER = breadth / expected breadth (1 - exp(-coverage)).
     verdict (first rule that applies):
       crosstalk            the species is a truth-panel species or another sample on the same flow
                            cells (barcode crosstalk; already scored 'ambiguous' at >= 5 reads)
       contaminant          reads >= --min-reads, BER >= --min-ber, est_identity >= --min-identity
       contaminant_relative same, but --min-relative-identity <= est_identity < --min-identity: a real
                            organism whose closest DB species is this one (an unlisted relative)
       not_supported        otherwise (reads that fit a truth genome better, a scatter of reads with
                            uneven coverage, e.g. a sister species of a truth genome)
Also summarises reads assigned to no truth genome (count, bases, median length, share < 200 bp).

Writes <out> (candidates with verdict) and <out>.unassigned.tsv.
"""
import argparse
import gzip
import math
import os
import subprocess
import tempfile
from collections import defaultdict

import numpy as np
import pandas as pd


def read_paf_groups(path):
    with gzip.open(path, "rt") if path.endswith(".gz") else open(path) as fh:
        group, cur = [], None
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[0] != cur:
                if group:
                    yield group
                group, cur = [], f[0]
            group.append(f)
        if group:
            yield group


def assign(group, sp_of, min_mapq=20, min_frac=0.5):
    prim = [f for f in group if "tp:A:P" in f[12:]]
    if not prim:
        return None
    f = prim[0]
    qlen, qs, qe, mapq = int(f[1]), int(f[2]), int(f[3]), int(f[11])
    if (qe - qs) < min_frac * qlen:
        return None
    sp = sp_of(f[5])
    if mapq < min_mapq:
        others = {sp_of(g[5]) for g in group if "tp:A:S" in g[12:]}
        if others != {sp}:
            return None
    return f


def union_len(iv):
    iv.sort()
    tot, ce = 0, -1
    for s, e in iv:
        if e > ce:
            tot += e - max(s, ce)
            ce = e
    return tot


def decide(sp, n_reads, est_identity, ber, crosstalk, a):
    if sp in crosstalk:
        return "crosstalk"
    if n_reads >= a.min_reads and ber >= a.min_ber:
        if est_identity >= a.min_identity:
            return "contaminant"
        if est_identity >= a.min_relative_identity:
            return "contaminant_relative"
    return "not_supported"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sample", required=True)
    ap.add_argument("--fastq", required=True)
    ap.add_argument("--truth", required=True, help="truth/<family>/<sample>.tsv")
    ap.add_argument("--truth-paf", required=True, help="truth/<family>/<sample>.paf.gz (panel-only mapping)")
    ap.add_argument("--panel", required=True, help="panel genomes.tsv (genome_id, species_taxid, ...)")
    ap.add_argument("--panel-fasta", required=True, help="panel all.fa.gz (contigs named <genome_id>__<n>)")
    ap.add_argument("--db-genomes", required=True, help="shared DB genomes.tsv")
    ap.add_argument("--db-genome-dir", required=True, help="directory of <genome_id>.fa")
    ap.add_argument("--candidates", required=True, help="TSV sample, species_taxid, species_name, tools")
    ap.add_argument("--crosstalk-species", nargs="*", default=[], help="species of other samples on the flow cells")
    ap.add_argument("--min-reads", type=int, default=20)
    ap.add_argument("--min-identity", type=float, default=0.95, help="estimated sequence identity (species level)")
    ap.add_argument("--min-relative-identity", type=float, default=0.85)
    ap.add_argument("--kmer", type=int, default=15, help="minimizer k of --preset (15 for map-ont)")
    ap.add_argument("--min-ber", type=float, default=0.8)
    ap.add_argument("--threads", type=int, default=2)
    ap.add_argument("--preset", default="map-ont")
    ap.add_argument("--tmp", default=None)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    panel = pd.read_csv(a.panel, sep="\t", dtype=str)
    db = pd.read_csv(a.db_genomes, sep="\t", dtype=str)
    cand = pd.read_csv(a.candidates, sep="\t", dtype={"species_taxid": str})
    cand = cand[cand["sample"] == a.sample]
    truth = pd.read_csv(a.truth, sep="\t", dtype={"species_taxid": str})

    # ---- unassigned reads (panel-only truth mapping)
    p_sp = dict(zip(panel.genome_id, panel.species_taxid))
    assigned = set()
    for g in read_paf_groups(a.truth_paf):
        if assign(g, lambda t: p_sp[t.split("__")[0]]) is not None:
            assigned.add(g[0][0])
    un_len = []
    n = 0
    with gzip.open(a.fastq, "rt") as fh:
        for i, line in enumerate(fh):
            if i % 4 == 0:
                rid = line[1:].split()[0]
            elif i % 4 == 1:
                n += 1
                if rid not in assigned:
                    un_len.append(len(line) - 1)
    un = np.array(un_len) if un_len else np.zeros(0)
    pd.DataFrame([dict(sample=a.sample, reads=n, unassigned_reads=len(un), unassigned_bases=int(un.sum()),
                       unassigned_median_bp=int(np.median(un)) if len(un) else 0,
                       unassigned_frac_lt200=round(float((un < 200).mean()), 4) if len(un) else 0.0,
                       unassigned_reads_ge1kb=int((un >= 1000).sum()))]).to_csv(
        a.out.replace(".tsv", "") + ".unassigned.tsv", sep="\t", index=False)

    if cand.empty:
        pd.DataFrame(columns=["sample", "species_taxid", "species_name", "tools", "reads", "median_match_frac", "est_identity",
                              "best_genome", "breadth", "coverage", "BER", "verdict"]).to_csv(a.out, sep="\t", index=False)
        return

    # ---- competitive mapping: panel + all DB genomes of the candidate species
    cg = db[db.species_taxid.isin(set(cand.species_taxid)) & ~db.genome_id.isin(set(panel.genome_id))]
    sp_of_g = {**p_sp, **dict(zip(cg.genome_id, cg.species_taxid))}
    glen = {**dict(zip(panel.genome_id, panel.length.astype(int))), **dict(zip(cg.genome_id, cg.length.astype(int)))}
    tmp = tempfile.mkdtemp(dir=a.tmp)
    ref = os.path.join(tmp, "ref.fa")
    with open(ref, "w") as out:
        with gzip.open(a.panel_fasta, "rt") as fh:
            for line in fh:
                out.write(line)
        for gid in cg.genome_id:
            with open(os.path.join(a.db_genome_dir, f"{gid}.fa")) as fh:
                k = 0
                for line in fh:
                    if line.startswith(">"):
                        k += 1
                        out.write(f">{gid}__c{k}\n")
                    else:
                        out.write(line)
    paf = os.path.join(tmp, "map.paf")
    subprocess.run(f"minimap2 -x {a.preset} -t {a.threads} -N 5 {ref} {a.fastq} > {paf} 2> /dev/null",
                   shell=True, check=True)

    def sp_of(t):
        return sp_of_g[t.split("__")[0]]

    reads, ident = defaultdict(int), defaultdict(list)
    iv = defaultdict(lambda: defaultdict(list))  # species -> genome -> contig intervals
    cset = set(cand.species_taxid)
    for g in read_paf_groups(paf):
        f = assign(g, sp_of)
        if f is None:
            continue
        sp = sp_of(f[5])
        if sp not in cset:
            continue
        reads[sp] += 1
        ident[sp].append(int(f[9]) / max(int(f[10]), 1))
        gid = f[5].split("__")[0]
        iv[sp][gid].append((f[5], int(f[7]), int(f[8])))
    os.remove(paf); os.remove(ref); os.rmdir(tmp)

    crosstalk = set(a.crosstalk_species) | set(panel.species_taxid)
    rows = []
    for _, c in cand.iterrows():
        sp = c.species_taxid
        best, bre, cov, ber = "", 0.0, 0.0, 0.0
        for gid, ivs in iv[sp].items():
            by_contig = defaultdict(list)
            for ctg, s, e in ivs:
                by_contig[ctg].append((s, e))
            covered = sum(union_len(v) for v in by_contig.values())
            aligned = sum(e - s for _, s, e in ivs)
            L = glen[gid]
            b, cv = covered / L, aligned / L
            exp_b = 1 - math.exp(-cv) if cv > 0 else 0
            if not best or b > bre:
                best, bre, cov, ber = gid, b, cv, (b / exp_b if exp_b else 0.0)
        med = float(np.median(ident[sp])) if ident[sp] else 0.0
        est = med ** (1.0 / a.kmer) if med > 0 else 0.0
        verdict = decide(sp, reads[sp], est, ber, crosstalk, a)
        rows.append(dict(sample=a.sample, species_taxid=sp, species_name=c.species_name, tools=c.tools,
                         truth_label=dict(zip(truth.species_taxid, truth.label)).get(sp, "negative"),
                         reads=reads[sp], median_match_frac=round(med, 4), est_identity=round(est, 4), best_genome=best, breadth=round(bre, 5),
                         coverage=round(cov, 5), BER=round(ber, 3), verdict=verdict))
    pd.DataFrame(rows).to_csv(a.out, sep="\t", index=False)


if __name__ == "__main__":
    main()
