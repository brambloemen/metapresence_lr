# Why Metapresence LR and KAPTAIN call *Candida dubliniensis* and *Shigella*

The S1 MicroBench run gave these false positives on the held-out mocks:

* *C. dubliniensis* in `zymo_gut`: Metapresence LR with 1,142 reads (coverage 0.69×, BER 0.84), KAPTAIN with 908 reads.
* *Shigella sonnei* and *S. flexneri* from *E. coli* reads (KAPTAIN called both with more than 11,000 reads).

sylph called neither.

## Check

The Zymo mock reads were mapped with `minimap2 -x map-ont -c --secondary=no` to a small competitive reference: all *E. coli* truth genomes, the Zymo *C. albicans* truth assembly, and their S1 decoys (*C. dubliniensis*, *Shigella sonnei/flexneri*, *Escherichia marmotae/fergusonii/albertii*).
`identity_check.py` keeps the longest alignment per read that covers at least 50% of the read, and gives each genome:

* the number of reads,
* the median and 10th-percentile alignment identity (matches / alignment length),
* MAPQ.

Output: `identity_check_zymo.txt`.

| zymo_gut | reads | median identity | 10th percentile |
|---|---|---|---|
| *C. albicans* (truth) | 1,610 | 0.993 | 0.977 |
| *C. dubliniensis* (decoy) | 1,258 | **0.798** | 0.715 |
| *E. coli* truth strains | 5.5k–12.5k each | 0.994 | 0.973–0.979 |
| *Shigella sonnei* (decoy) | 296 | **0.802** | 0.697 |
| *Shigella flexneri* (decoy) | 258 | **0.746** | 0.681 |

## Reading

* **Not misplaced multi-mappers.** The *C. dubliniensis* reads have MAPQ 60 but only about 80% identity. That is roughly the genome-wide identity between *C. albicans* and *C. dubliniensis*.
  * The Zymo *C. albicans* assembly has 13,062 contigs and 12.6 Mbp, against a haploid genome of about 14.3 Mbp.
  * The likely explanation is that these are *C. albicans* reads from regions missing in that assembly, which fall back to the nearest complete genome.
  * The truth assembly is incomplete, not the sample.
* **BER and FUG cannot see this.** The reads are spread evenly over the decoy (BER 0.84), because a whole genome's worth of sister-species reads hits it uniformly. Uniformity checks that reads are spread out, not that they belong to that genome.
* **For *Candida*, a per-genome identity filter would remove the false positive.** One example: require the genome's median read identity to be within about 5 points of the sample's best-supported genomes.
* **For *Shigella* this check is not conclusive.** *E. coli* and *Shigella* share about 97% ANI, so *E. coli* reads that prefer a *Shigella* genome should be about 97–99% identical to it, not 80%. The ~0.80-identity reads seen here are most likely reads of the 15 other gut species that have no home in this reduced reference: there are 296 here, against 168 in the full-DB Metapresence call. The same applies to CAMI's *Bordetella parapertussis* false positive next to *B. pertussis*, which is about 98% ANI. An identity filter is unlikely to separate species this close, and testing it needs the full S1 reference.
  * It has to be *relative* to the sample. CAMI II CLR reads are only 85–90% identical to their true source, so a fixed cut-off of 0.9 would reject everything there.
  * Under S2 (strain swap) true-species identity drops only to the within-species ANI (> 0.95), which still separates them from an 80%-ANI sister species.

## Caveats

* The *Shigella* rows in the table come from the reduced reference and are not evidence either way (see above).

* The reference here is reduced. In `zymo_hmw`, reads from the other six species have no home, so they land on *Escherichia* decoys at about 0.80 identity. That is why the HMW decoy counts are inflated. The `zymo_gut` *Candida* numbers agree with the full-DB run (1,258 vs 1,142 reads).
* This is a diagnosis on two samples, not a validated filter. It should be tested on S2, on CAMI, and against the calibration set before it goes into Metapresence.
