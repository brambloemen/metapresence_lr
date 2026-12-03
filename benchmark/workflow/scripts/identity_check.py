"""Per-genome alignment identity of reads in a competitive mapping (PAF, primary only).
Question: do reads that land on decoy sister species (C. dubliniensis, Shigella) have lower identity
than reads on the true genome, so that an identity filter could reject the decoy?"""
import sys
import pandas as pd

d = sys.argv[1]
c2g = pd.read_csv(f"{d}/contig2genome.tsv", sep="\t", header=None, names=["contig", "genome"]).set_index("contig").genome
for s in ["zymo_gut", "zymo_hmw"]:
    p = pd.read_csv(f"{d}/{s}.paf", sep="\t", header=None, usecols=[0, 1, 2, 3, 5, 9, 10, 11],
                    names=["read", "qlen", "qs", "qe", "contig", "match", "blen", "mapq"])
    p = p.sort_values("blen", ascending=False).drop_duplicates("read")  # one (longest) alignment per read
    p["genome"] = p.contig.map(c2g)
    p["ident"] = p.match / p.blen
    p["qcov"] = (p.qe - p.qs) / p.qlen
    p = p[p.qcov >= 0.5]
    g = p.groupby("genome").agg(reads=("read", "size"), med_ident=("ident", "median"),
                                q10_ident=("ident", lambda x: x.quantile(0.1)), med_mapq=("mapq", "median"),
                                frac_mapq0=("mapq", lambda x: (x == 0).mean()))
    print(f"== {s}\n{g.sort_values('reads', ascending=False).round(4).to_string()}\n")
