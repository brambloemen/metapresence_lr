#!/usr/bin/env python3
"""Keep reads of at least --min-len bases (a minimum read-length cut-off, as applied by e.g.
chopper/filtlong/NanoFilt in long-read pipelines). Reports kept reads and bases to stderr."""
import argparse
import gzip
import sys


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--min-len", type=int, required=True)
    ap.add_argument("--fastq", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    n = kept = b = kb = 0
    with gzip.open(a.fastq, "rt") as fh, gzip.open(a.out, "wt", compresslevel=3) as out:
        while True:
            rec = [fh.readline() for _ in range(4)]
            if not rec[0]:
                break
            L = len(rec[1]) - 1
            n += 1; b += L
            if L >= a.min_len:
                out.writelines(rec); kept += 1; kb += L
    print(f"min_len={a.min_len} reads {kept}/{n} ({kept / max(n, 1):.3f}) bases {kb}/{b} ({kb / max(b, 1):.3f})",
          file=sys.stderr)


if __name__ == "__main__":
    main()
