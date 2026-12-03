#!/usr/bin/env bash
# Download one SRA run from the AWS Open Data mirror, stream it to FASTQ and
# randomly subsample it to a target number of bases (single pass, fixed seed).
# usage: fetch_sra.sh <run_acc> <total_bases> <target_bases|all> <seed> <out.fastq.gz> <tmpdir> <threads> [download|stream]
#
# mode stream (for disk-limited machines): no .sra file is stored. The run is read remotely in
# 20 evenly spaced windows of consecutive reads (systematic sample over the run's time course)
# whose sizes add up to the target. Composition is not time-dependent in a sequencing run, but read order is,
# so this is close to, though not identical to, a random subsample.
set -euo pipefail
acc=$1; total=$2; target=$3; seed=$4; out=$5; tmp=$6; threads=${7:-4}; mode=${8:-download}
mkdir -p "$tmp" "$(dirname "$out")"
sra="$tmp/$acc.sra"
url="https://sra-pub-run-odp.s3.amazonaws.com/sra/$acc/$acc"
if [[ "$mode" == "stream" && "$target" != "all" ]]; then
  # estimate the spot count from the first 20k reads
  mean=$(fastq-dump --stdout -X 20000 "$url" 2>/dev/null | seqkit stats -T | awk 'NR==2{print $7}')
  spots=$(python3 -c "print(int(0.9*$total/$mean))")   # 10% margin: early reads can be shorter/longer than average
  per=$(python3 -c "print(int($target/20/$mean)+1)")
  : > "$out.tmp"
  for i in $(seq 0 19); do
    start=$(python3 -c "print(1+int($i*($spots-$per)/19))")
    fastq-dump --stdout -N "$start" -X "$((start+per-1))" "$url" 2>/dev/null | pigz -p "$threads" >> "$out.tmp"
  done
  mv "$out.tmp" "$out"
  exit 0
fi
for i in 1 2 3 4 5; do
  curl -sS --fail --retry 5 --retry-delay 10 -C - -o "$sra" "$url" && break
  echo "download attempt $i failed, retrying" >&2; sleep $((i*20))
done
if [[ "$target" == "all" ]] || (( target >= total )); then
  fastq-dump --stdout "$sra" 2>/dev/null | pigz -p "$threads" > "$out.tmp"
else
  frac=$(python3 -c "print(min(1.0, $target/$total))")
  fastq-dump --stdout "$sra" 2>/dev/null | seqkit sample -s "$seed" -p "$frac" 2>/dev/null | pigz -p "$threads" > "$out.tmp"
fi
rm -f "$sra"
mv "$out.tmp" "$out"
