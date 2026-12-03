#!/usr/bin/env python3
"""Build an in-silico mixture from monoculture reads (real R10.4.1 error profiles).

Each component contributes fraction * target_bases, drawn by Bernoulli sampling with a
fixed seed. Read names are prefixed with the source monoculture ("<sample>|<read>") so
the read origin is known exactly. If a monoculture has fewer bases than requested, all
its reads are used and the shortfall is reported in the composition file.
"""
import argparse
import gzip
import random


def read_records(path):
    with gzip.open(path, "rt") as fh:
        while True:
            rec = [fh.readline() for _ in range(4)]
            if not rec[0]:
                return
            yield rec


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mixture", required=True)
    ap.add_argument("--table", required=True)
    ap.add_argument("--fastq", nargs="+", required=True, help="sample=path pairs")
    ap.add_argument("--target-bases", type=float, required=True)
    ap.add_argument("--seed", type=int, default=11)
    ap.add_argument("--out", required=True)
    ap.add_argument("--composition", required=True)
    args = ap.parse_args()
    paths = dict(x.split("=", 1) for x in args.fastq)
    comp = []
    with open(args.table) as fh:
        fh.readline()
        for line in fh:
            m, s, f = line.split()
            if m == args.mixture:
                comp.append((s, float(f)))
    rng = random.Random(args.seed)
    rows = []
    with gzip.open(args.out, "wt", compresslevel=3) as out:
        for s, f in comp:
            total = sum(len(r[1]) - 1 for r in read_records(paths[s]))
            want = f * args.target_bases
            p = min(1.0, want / total) if total else 0.0
            got = 0
            for r in read_records(paths[s]):
                if rng.random() < p:
                    out.write("@" + s + "|" + r[0][1:])
                    out.write(r[1]); out.write("+\n"); out.write(r[3])
                    got += len(r[1]) - 1
            rows.append((s, f, int(want), got, total))
    with open(args.composition, "w") as out:
        out.write("sample\tfraction\twanted_bases\tgot_bases\tavailable_bases\n")
        for r in rows:
            out.write("\t".join(map(str, r)) + "\n")


if __name__ == "__main__":
    main()
