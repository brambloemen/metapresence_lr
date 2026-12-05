#!/usr/bin/env python3
"""Bernoulli read subsample of a FASTQ to about --target-bases (keep each read with p = target / total bases)."""
import argparse
import gzip
import random
import sys


def records(path):
    with gzip.open(path, "rt") as fh:
        while True:
            rec = [fh.readline() for _ in range(4)]
            if not rec[0]:
                return
            yield rec


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fastq", required=True)
    ap.add_argument("--target-bases", type=float, required=True)
    ap.add_argument("--seed", type=int, default=11)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    total = sum(len(r[1]) - 1 for r in records(a.fastq))
    p = min(1.0, a.target_bases / total)
    rng = random.Random(a.seed)
    n = kept = kb = 0
    with gzip.open(a.out, "wt", compresslevel=3) as out:
        for r in records(a.fastq):
            n += 1
            if rng.random() < p:
                out.writelines(r); kept += 1; kb += len(r[1]) - 1
    print(f"p={p:.5f} reads {kept}/{n} bases {kb}/{total} target {int(a.target_bases)}", file=sys.stderr)


if __name__ == "__main__":
    main()
