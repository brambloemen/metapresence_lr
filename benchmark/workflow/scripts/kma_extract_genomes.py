#!/usr/bin/env python3
"""Extract one representative genome per species from a KMA database (KAPTAIN production DB),
so Metapresence maps against exactly the sequences KAPTAIN uses.
Writes one plain multi-FASTA (contigs renamed <accession>__<n>) and a contig->genome table for metapresence -input_bins."""
import argparse
import subprocess
import sys


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--kma-db", required=True, help="KMA DB prefix")
    ap.add_argument("--lookup", required=True)
    ap.add_argument("--representatives", required=True)
    ap.add_argument("--out-fasta", required=True)
    ap.add_argument("--out-bins", required=True)
    ap.add_argument("--chunk", type=int, default=5000)
    args = ap.parse_args()
    keep = set(l.strip() for l in open(args.representatives) if l.strip())
    acc_of = {}
    with open(args.lookup) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 3 and f[2] in keep:
                acc_of[f[0]] = f[2]
    idx = []
    with open(args.kma_db + ".name") as fh:
        for i, line in enumerate(fh, 1):
            if line.rstrip("\n") in acc_of:
                idx.append(i)
    n = {}
    with open(args.out_fasta, "w") as fa, open(args.out_bins, "w") as bins:
        for k in range(0, len(idx), args.chunk):
            seqs = ",".join(map(str, idx[k:k + args.chunk]))
            p = subprocess.Popen(["kma", "seq2fasta", "-t_db", args.kma_db, "-seqs", seqs], stdout=subprocess.PIPE, text=True)
            for line in p.stdout:
                if line.startswith(">"):
                    acc = acc_of[line[1:].rstrip("\n")]
                    n[acc] = n.get(acc, 0) + 1
                    cid = f"{acc}__{n[acc]}"
                    fa.write(f">{cid}\n")
                    bins.write(f"{cid}\t{acc}\n")
                else:
                    fa.write(line)
            if p.wait():
                raise SystemExit("kma seq2fasta failed")
    print(f"{len(n)} genomes, {sum(n.values())} sequences", file=sys.stderr)

if __name__ == "__main__":
    main()
