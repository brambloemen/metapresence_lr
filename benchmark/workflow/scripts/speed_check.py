"""Compare two metapresence.py versions on the same BAMs: identical outputs? wall time and peak RSS.

Each run is a separate process; peak RSS comes from wait4() of that child only.
usage: speed_check.py --old OLD.py --new NEW.py --ref GENOME_DIR --bams a.bam b.bam ... --out table.tsv [--args "--long_reads -p 4"]
"""
import argparse
import filecmp
import os
import shlex
import subprocess
import sys
import tempfile
import time


def run(script, ref, bam, prefix, extra):
    cmd = [sys.executable, script, ref, bam, "-o", prefix, "--quiet"] + shlex.split(extra)
    t0 = time.perf_counter()
    p = subprocess.Popen(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
    _, status, ru = os.wait4(p.pid, 0)
    wall = time.perf_counter() - t0
    if os.waitstatus_to_exitcode(status) != 0:
        sys.exit(f"failed: {' '.join(cmd)}\n{p.stderr.read().decode()}")
    return wall, ru.ru_maxrss / 1024  # MB (Linux reports KiB)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--old", required=True)
    ap.add_argument("--new", required=True)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--bams", nargs="+", required=True)
    ap.add_argument("--args", default="--long_reads -p 4")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    rows = ["sample\tmapped_reads\told_wall_s\tnew_wall_s\tspeedup\told_rss_mb\tnew_rss_mb\tidentical"]
    with tempfile.TemporaryDirectory() as d:
        for bam in a.bams:
            s = os.path.basename(bam).removesuffix(".bam")
            n = subprocess.run(["samtools", "view", "-c", "-F", "0x904", bam], capture_output=True, text=True).stdout.strip()
            res = {}
            for tag, script in (("old", a.old), ("new", a.new)):
                res[tag] = run(script, a.ref, bam, f"{d}/{tag}_{s}", a.args)
            same = all(filecmp.cmp(f"{d}/old_{s}_{k}.tsv", f"{d}/new_{s}_{k}.tsv", shallow=False)
                       for k in ("metrics", "abundances"))
            (ow, orss), (nw, nrss) = res["old"], res["new"]
            rows.append(f"{s}\t{n}\t{ow:.1f}\t{nw:.1f}\t{ow / nw:.2f}\t{orss:.0f}\t{nrss:.0f}\t{same}")
            print(rows[-1], flush=True)
    with open(a.out, "w") as fh:
        fh.write("\n".join(rows) + "\n")


if __name__ == "__main__":
    main()
