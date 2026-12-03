#!/usr/bin/env python3
"""Download the NCBI genomes of a selection table into the genome store (parallel curl)."""
import argparse
import concurrent.futures as cf
import os
import subprocess
import sys


def fetch(url, path, retries=4):
    if os.path.exists(path) and os.path.getsize(path) > 0:
        return path, "cached"
    os.makedirs(os.path.dirname(path), exist_ok=True)
    tmp = path + ".part"
    for _ in range(retries):
        r = subprocess.run(["curl", "-sS", "--fail", "--retry", "3", "-o", tmp, url], capture_output=True, text=True)
        if r.returncode == 0:
            # validate gzip
            if subprocess.run(["gzip", "-t", tmp], capture_output=True).returncode == 0:
                os.replace(tmp, path)
                return path, "ok"
    return path, f"FAILED {url}"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--selection", required=True)
    ap.add_argument("--jobs", type=int, default=8)
    ap.add_argument("--done", required=True)
    args = ap.parse_args()
    jobs = []
    with open(args.selection) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            r = dict(zip(header, line.rstrip("\n").split("\t")))
            if r["url"]:
                jobs.append((r["url"], r["path"]))
    failed = []
    with cf.ThreadPoolExecutor(args.jobs) as ex:
        for path, status in ex.map(lambda j: fetch(*j), jobs):
            if status.startswith("FAILED"):
                failed.append(status)
    missing = [p for _, p in jobs if not os.path.exists(p)]
    if failed or missing:
        sys.exit("download failures:\n" + "\n".join(failed + missing))
    with open(args.done, "w") as out:
        out.write(f"{len(jobs)} genomes\n")


if __name__ == "__main__":
    main()
