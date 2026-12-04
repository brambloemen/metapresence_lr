#!/usr/bin/env python3
"""Read length per species: is fragment length taxon-dependent?

MicroBench: reads are assigned to species exactly as in truth_microbench.py (primary alignment
covering >= 50% of the read, MAPQ >= 20 or all secondaries on the same species) from the truth
PAF (competitive mapping against all truth genomes). CAMI: exact read origin from reads_mapping.

Per sample x species: read count, length quantiles, fraction below 0.5/1/2 kb, and a gamma fit by
the method of moments (shape = mean^2/var, scale = var/mean). Per sample: Kruskal-Wallis H across
species (species with >= --min-reads reads) and its effect size epsilon^2 = H / (n - 1), the
share of length-rank variance explained by species (0 = none, 1 = all).
Also writes a log10-binned length histogram per sample x species for plotting.

Usage:
  length_by_species.py --microbench-truth <W>/truth/microbench --panel <W>/refdb/microbench/panel/genomes.tsv \
      --cami <W>/data/cami3 --out-dir results/analysis
"""
import argparse
import glob
import gzip
import os
from collections import defaultdict

import numpy as np
import pandas as pd

# Cell-envelope class of the Zymo community members (genus level), for the Gram test.
GRAM = {
    "Bacillus": "positive", "Staphylococcus": "positive", "Listeria": "positive", "Enterococcus": "positive",
    "Limosilactobacillus": "positive", "Lactobacillus": "positive", "Faecalibacterium": "positive",
    "Roseburia": "positive", "Clostridioides": "positive", "Bifidobacterium": "positive",
    "Streptococcus": "positive", "Rothia": "positive", "Schaalia": "positive", "Actinomyces": "positive",
    "Escherichia": "negative", "Salmonella": "negative", "Pseudomonas": "negative", "Bacteroides": "negative",
    "Prevotella": "negative", "Veillonella": "negative", "Fusobacterium": "negative", "Akkermansia": "negative",
    "Neisseria": "negative", "Haemophilus": "negative", "Porphyromonas": "negative",
    "Saccharomyces": "yeast", "Candida": "yeast", "Methanobrevibacter": "archaeon",
}
BINS = np.logspace(2, 5, 31)  # 100 bp .. 100 kb


def kruskal(groups):
    """Kruskal-Wallis H (tie-corrected) and epsilon^2 for a list of 1-D arrays."""
    allv = np.concatenate(groups)
    n = len(allv)
    order = allv.argsort(kind="mergesort")
    ranks = np.empty(n)
    sv = allv[order]
    # average ranks for ties
    _, idx, counts = np.unique(sv, return_index=True, return_counts=True)
    avg = idx + (counts + 1) / 2.0
    ranks[order] = np.repeat(avg, counts)
    h, a = 0.0, 0
    for g in groups:
        r = ranks[a:a + len(g)]
        h += len(g) * (r.mean() - (n + 1) / 2) ** 2
        a += len(g)
    h *= 12.0 / (n * (n + 1))
    tie = 1 - (counts ** 3 - counts).sum() / (n ** 3 - n)
    h = h / tie if tie > 0 else h
    return h, h / (n - 1)


def summarise(sample, dataset, lengths, names, min_reads):
    rows, hist = [], []
    for sp, v in lengths.items():
        v = np.asarray(v)
        if len(v) < min_reads:
            continue
        m, var = v.mean(), v.var()
        genus = names.get(sp, "").split(" ")[0]
        rows.append(dict(dataset=dataset, sample=sample, species_taxid=sp, species_name=names.get(sp, ""),
                         envelope=GRAM.get(genus, ""), n_reads=len(v), mean_bp=round(m), p10_bp=int(np.percentile(v, 10)),
                         median_bp=int(np.median(v)), p90_bp=int(np.percentile(v, 90)),
                         frac_lt500=round(float((v < 500).mean()), 4), frac_lt750=round(float((v < 750).mean()), 4),
                         frac_lt1000=round(float((v < 1000).mean()), 4), frac_lt1500=round(float((v < 1500).mean()), 4),
                         frac_lt2000=round(float((v < 2000).mean()), 4),
                         gamma_shape=round(m * m / var, 3) if var else np.nan, gamma_scale=round(var / m, 1) if m else np.nan))
        h, _ = np.histogram(v, bins=BINS)
        for lo, c in zip(BINS[:-1], h):
            hist.append(dict(dataset=dataset, sample=sample, species_taxid=sp, bin_lo=int(lo), frac=round(c / len(v), 5)))
    keep = [np.asarray(v) for sp, v in lengths.items() if len(v) >= min_reads]
    test = {}
    if len(keep) >= 2:
        # subsample large groups so H is not dominated by n (effect size is what matters)
        rng = np.random.default_rng(1)
        keep = [g if len(g) <= 5000 else rng.choice(g, 5000, replace=False) for g in keep]
        h, eps = kruskal(keep)
        test = dict(dataset=dataset, sample=sample, n_species=len(keep), kruskal_H=round(h, 1), epsilon2=round(eps, 4))
    return rows, hist, test


def microbench(truth_dir, panel_path, min_mapq=20, min_frac=0.5):
    panel = pd.read_csv(panel_path, sep="\t", dtype=str).set_index("genome_id")
    names = dict(zip(panel.species_taxid, panel.species_name))
    for paf in sorted(glob.glob(os.path.join(truth_dir, "*.paf.gz"))):
        sample = os.path.basename(paf)[:-7]
        lengths = defaultdict(list)

        def flush(group):
            prim = [f for f in group if "tp:A:P" in f[12:]]
            if not prim:
                return
            f = prim[0]
            qlen, qs, qe, mapq = int(f[1]), int(f[2]), int(f[3]), int(f[11])
            if (qe - qs) < min_frac * qlen:
                return
            sp = panel.at[f[5].split("__")[0], "species_taxid"]
            if mapq < min_mapq:
                others = {panel.at[g[5].split("__")[0], "species_taxid"] for g in group if "tp:A:S" in g[12:]}
                if others != {sp}:
                    return
            lengths[sp].append(qlen)

        with gzip.open(paf, "rt") as fh:
            group, cur = [], None
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if f[0] != cur:
                    flush(group)
                    group, cur = [], f[0]
                group.append(f)
            flush(group)
        yield sample, lengths, names


def cami(data_dir, taxdump_names=None):
    for fq in sorted(glob.glob(os.path.join(data_dir, "*_gut_*.fastq.gz"))):
        sample = os.path.basename(fq)[:-9]
        mp = fq.replace(".fastq.gz", ".reads_mapping.tsv.gz")
        if not os.path.exists(mp):
            continue
        origin = {}
        with gzip.open(mp, "rt") as fh:
            fh.readline()
            for line in fh:
                a = line.split("\t", 3)
                origin[a[0]] = a[2].split(".")[0]  # taxid (strain suffix dropped)
        lengths = defaultdict(list)
        with gzip.open(fq, "rt") as fh:
            for i, line in enumerate(fh):
                if i % 4 == 0:
                    rid = line[1:].split()[0]
                elif i % 4 == 1:
                    t = origin.get(rid)
                    if t is not None:
                        lengths[t].append(len(line) - 1)
        yield sample, lengths, {}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--microbench-truth")
    ap.add_argument("--panel")
    ap.add_argument("--cami", nargs="*", default=[])
    ap.add_argument("--min-reads", type=int, default=200)
    ap.add_argument("--out-dir", required=True)
    a = ap.parse_args()
    os.makedirs(a.out_dir, exist_ok=True)
    rows, hist, tests = [], [], []
    sources = []
    if a.microbench_truth:
        sources.append(("microbench", microbench(a.microbench_truth, a.panel)))
    for d in a.cami:
        sources.append((os.path.basename(os.path.normpath(d)), cami(d)))
    for dataset, it in sources:
        for sample, lengths, names in it:
            r, h, t = summarise(sample, dataset, lengths, names, a.min_reads)
            rows += r; hist += h
            if t:
                tests.append(t)
            print(sample, len(r), t.get("epsilon2"), flush=True)
    pd.DataFrame(rows).to_csv(os.path.join(a.out_dir, "read_length_by_species.tsv"), sep="\t", index=False)
    pd.DataFrame(tests).to_csv(os.path.join(a.out_dir, "read_length_by_species_test.tsv"), sep="\t", index=False)
    pd.DataFrame(hist).to_csv(os.path.join(a.out_dir, "read_length_by_species_hist.tsv"), sep="\t", index=False)


if __name__ == "__main__":
    main()
