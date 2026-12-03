# Upstream PR #6 speed-up on long reads

The bam-parsing change is by Yongjiang Xu ([@Xu-Yongjiang](https://github.com/Xu-Yongjiang)), from
[MetabioinfomicsLab/metapresence#6](https://github.com/MetabioinfomicsLab/metapresence/pull/6). It was ported onto this
branch's long-read parsing in commit 43fbf4b.

Old code: for every contig, it built a per-base difference array and looped over every position in Python.
New code: depth is the sum of the alignment interval lengths, and breadth is their running union.
The union relies on alignments arriving in coordinate order, which always holds because `pysam.fetch()` needs an indexed, sorted BAM.

## Check

`workflow/scripts/speed_check.py` runs the pre-patch and patched `metapresence.py --long_reads -p 4` on the same BAMs.
It compares the `_metrics.tsv` and `_abundances.tsv` outputs byte for byte and records wall time and peak RSS.

* **BAMs:** the 10 MicroBench ONT alignments left by an interrupted S2 run, against the S2 shared DB (~1 Gbp, 4 cores).
* **Short-read regression:** the bowtie2 `toy_example` also gives byte-identical outputs before and after the patch.

| sample | mapped reads | old (s) | new (s) | speed-up | old RSS (MB) | new RSS (MB) | identical |
|---|---:|---:|---:|---:|---:|---:|---|
| mix_1 | 128,008 | 34.9 | 3.2 | 11.0x | 343 | 177 | yes |
| mix_2 | 139,418 | 17.1 | 5.1 | 3.4x | 430 | 231 | yes |
| mix_3 | 180,821 | 15.5 | 3.5 | 4.4x | 337 | 203 | yes |
| mono_desulfobacca | 6,124 | 19.7 | 2.8 | 7.1x | 402 | 238 | yes |
| mono_kangiella | 98,889 | 8.5 | 4.3 | 2.0x | 377 | 218 | yes |
| mono_methanocaldococcus | 154,437 | 10.6 | 4.6 | 2.3x | 452 | 289 | yes |
| mono_pelobacter | 36,459 | 13.1 | 5.0 | 2.6x | 443 | 282 | yes |
| mono_sagittula | 462 | 7.6 | 1.9 | 3.9x | 406 | 266 | yes |
| mono_thermanaerovibrio | 49,678 | 19.9 | 5.3 | 3.8x | 458 | 236 | yes |
| mono_zymomonas | 178 | 11.2 | 2.7 | 4.1x | 492 | 308 | yes |

The median speed-up is 3.9x. In total, 158 s dropped to 38 s, and peak RSS fell by a median of 40%.

## Reading

* **All 10 outputs are identical.** This confirms the PR's claim that outputs don't change, including with this branch's long-read rules: aligned reference end, supplementary alignments counted, secondary alignments skipped.
* **The old cost grew with the reference, not with the reads.** *mono_zymomonas* has 178 reads and still took 11 s, because every contig that any read touched was scanned base by base.
  * The new run time hits a floor of about 2–5 s, set by FASTA and BAM parsing.
  * So the gain should be larger with production-sized references, such as the KAPTAIN-derived genome set on HPC, and smaller for small references.
* **Run-to-run timing noise wasn't measured** (one run per version, against the PR's warm-up plus five runs). Single ratios carry roughly ±20%. The direction and the identical outputs are the robust part.
* **The memory figure is the peak RSS of the largest process** reported by `wait4()`. It drops because the per-contig integer list (8 bytes or more per base) is gone.
