#!/usr/bin/env python3
"""Stream one CAMI II toy-HMP sample tarball (about 10 GB) in a single pass and keep only
  * a random subsample of the long reads (Bernoulli per read, fixed seed), gzipped
  * reads_mapping.tsv.gz (read -> genome, the exact read-level truth)
The reads inside the tarball are uncompressed (~2x the bases), so nothing large is stored.
The subsampling probability is target_bases / expected_bases (CAMISIM 'size' setting, 5 Gbp).
"""
import argparse
import gzip
import os
import random
import shutil
import subprocess
import sys
import tarfile


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--url", required=True)
    ap.add_argument("--target-bases", default="all")
    ap.add_argument("--expected-bases", type=float, default=5.0e9)
    ap.add_argument("--seed", type=int, default=11)
    ap.add_argument("--out-reads", required=True)
    ap.add_argument("--out-mapping", required=True)
    args = ap.parse_args()
    p = 1.0 if args.target_bases == "all" else min(1.0, float(args.target_bases) / args.expected_bases)
    rng = random.Random(args.seed)
    curl = subprocess.Popen(["curl", "-sS", "--fail", "--retry", "5", args.url], stdout=subprocess.PIPE)
    got_reads = got_map = False
    kept = total = 0
    with tarfile.open(fileobj=curl.stdout, mode="r|gz") as tar:
        for m in tar:
            name = os.path.basename(m.name)
            if name in ("anonymous_reads.fq", "anonymous_reads.fq.gz"):
                fh = tar.extractfile(m)
                if name.endswith(".gz"):
                    fh = gzip.open(fh)
                tmp = args.out_reads + ".tmp"
                with gzip.open(tmp, "wb", compresslevel=3) as out:
                    while True:
                        rec = [fh.readline() for _ in range(4)]
                        if not rec[0]:
                            break
                        total += 1
                        if p >= 1.0 or rng.random() < p:
                            out.write(b"".join(rec))
                            kept += len(rec[1]) - 1
                os.replace(tmp, args.out_reads)
                got_reads = True
            elif name == "reads_mapping.tsv.gz":
                with open(args.out_mapping + ".tmp", "wb") as out:
                    shutil.copyfileobj(tar.extractfile(m), out)
                os.replace(args.out_mapping + ".tmp", args.out_mapping)
                got_map = True
            if got_reads and got_map:
                break
    curl.kill()
    if not (got_reads and got_map):
        sys.exit(f"missing members: reads={got_reads} mapping={got_map}")
    print(f"reads seen {total}, kept bases {kept}", file=sys.stderr)


if __name__ == "__main__":
    main()
