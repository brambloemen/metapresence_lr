#!/usr/bin/env python3
"""Build an in-silico mixture from monoculture reads (real R10.4.1 error profiles).

Each component contributes fraction * target_bases, drawn by Bernoulli sampling with a
fixed seed. Read names are prefixed with the source monoculture ("<sample>|<read>") so
the read origin is known exactly. If a monoculture has fewer bases than requested, all
its reads are used and the shortfall is reported in the composition file.

Length model (optional columns `mean_bp` and `shape` in the table): every selected read is cut
into consecutive pieces whose lengths are drawn from a gamma distribution with that mean and
shape, mimicking taxon-dependent DNA fragmentation during extraction. Cutting keeps all bases, so
each species keeps its share of BASES and short-fragment species contribute more (shorter)
reads, as for a library made from a fixed DNA mass. Reads shorter than a drawn length stay
whole, so a species cannot get longer than its source monoculture; the realised length
distribution is reported in the composition file. Pieces are named "<sample>|<read>_f<k>".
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
            x = line.split()
            if x[0] == args.mixture:
                model = (float(x[3]), float(x[4])) if len(x) >= 5 else None
                comp.append((x[1], float(x[2]), model))
    rng = random.Random(args.seed)
    cut = random.Random(args.seed + 1)  # separate stream: selection is identical with and without a length model
    rows = []
    with gzip.open(args.out, "wt", compresslevel=3) as out:
        for s, f, model in comp:
            total = sum(len(r[1]) - 1 for r in read_records(paths[s]))
            want = f * args.target_bases
            p = min(1.0, want / total) if total else 0.0
            got, lens = 0, []
            for r in read_records(paths[s]):
                if rng.random() >= p:
                    continue
                name = r[0][1:].split()[0]
                seq, qual = r[1].rstrip("\n"), r[3].rstrip("\n")
                if model is None:
                    pieces = [(0, len(seq))]
                else:
                    pieces = fragment(len(seq), model[0], model[1], cut)
                for k, (a, b) in enumerate(pieces):
                    tag = name if model is None else f"{name}_f{k}"
                    out.write(f"@{s}|{tag}\n{seq[a:b]}\n+\n{qual[a:b]}\n")
                    lens.append(b - a)
                got += len(seq)
            lens.sort()
            q = lambda x: lens[min(len(lens) - 1, int(x * len(lens)))] if lens else 0
            mean = sum(lens) / len(lens) if lens else 0
            rows.append((s, f, int(want), got, total, model[0] if model else "", model[1] if model else "",
                         len(lens), round(mean), q(0.1), q(0.5), q(0.9)))
    with open(args.composition, "w") as out:
        out.write("sample\tfraction\twanted_bases\tgot_bases\tavailable_bases\ttarget_mean_bp\ttarget_shape\t"
                  "n_reads\tmean_bp\tp10_bp\tmedian_bp\tp90_bp\n")
        for r in rows:
            out.write("\t".join(map(str, r)) + "\n")


def fragment(n, mean, shape, rng, min_piece=100):
    """Cut a read of length n into consecutive gamma-length pieces (mean, shape); no base is lost:
    a remainder shorter than min_piece is merged into the last piece."""
    pieces, a = [], 0
    while a < n:
        L = max(min_piece, int(round(rng.gammavariate(shape, mean / shape))))
        b = n if n - (a + L) < min_piece else a + L
        pieces.append((a, b))
        a = b
    return pieces


if __name__ == "__main__":
    main()
