# Long-read species-presence benchmark

Benchmarks **Metapresence in long-read mode** (`metapresence.py --long_reads`, this repository) against
**KAPTAIN** (KMA), **Kraken2** (+Bracken), **sylph** and **Metabuli** on Oxford Nanopore (MicroBench), simulated ONT R10
(CAMI III) and simulated PacBio CLR (CAMI II) data, with ground truth.
Metapresence v1.0 (`--unpaired`, commit 11af7b3) runs on the same alignments, so the effect of the long-read changes can be measured.
The Metapresence under test includes the bam-parsing speed-up by Yongjiang Xu ([@Xu-Yongjiang](https://github.com/Xu-Yongjiang),
upstream [PR #6](https://github.com/MetabioinfomicsLab/metapresence/pull/6)), which leaves outputs unchanged (`results/analysis/pr6_speedup.md`).

Everything is a single Snakemake workflow. The same code runs on a laptop/cloud VM (`config.cloud.yaml`,
subsampled data, shared databases) and on a SLURM cluster (`config.hpc.yaml`, full data, shared + production databases).

## Quick start

```bash
cd benchmark
mamba create -n snakemake -c conda-forge -c bioconda snakemake=9 snakemake-executor-plugin-slurm
conda activate snakemake

# HPC: 1) build conda envs on the head node  2) edit workdir + partition  3) run
snakemake --profile profiles/slurm --configfile config/config.hpc.yaml --conda-create-envs-only
$EDITOR config/config.hpc.yaml profiles/slurm/config.yaml          # workdir, slurm_partition, DB paths
snakemake --profile profiles/slurm --configfile config/config.hpc.yaml data        # downloads (local rules)
snakemake --profile profiles/slurm --configfile config/config.hpc.yaml databases   # DB downloads + builds
snakemake --profile profiles/slurm --configfile config/config.hpc.yaml             # everything else + evaluation

# Single machine
snakemake --profile profiles/local --configfile config/config.cloud.yaml
# Smoke test (2 monocultures x 20 Mbp, tiny DB, ~20 min on 4 cores)
snakemake --profile profiles/local --configfile config/config.test.yaml
```

Summary tables are written to `<workdir>/eval/` and copied into `benchmark/results/<run_name>/`.

## Datasets and ground truth

| Family | Samples | Truth |
|---|---|---|
| `microbench` monocultures (15) | [MicroBench](https://github.com/Kirk3gaard/MicroBench) ONT R10.4.1 isolates | 1 species each, re-derived by competitive mapping |
| `microbench` mixtures `mix_1..3` | in-silico mixes of 10 monocultures, 30% … 0.1% | exact read origin + competitive mapping |
| `microbench` Zymo mocks | `zymo_hmw` (D6322, 8 spp), `zymo_gut` (D6331, 21 strains, staggered to 0.0001%), `zymo_oral` (D6332) | competitive mapping to the Zymo reference genomes |
| `cami2_gut` | CAMI II toy human-microbiome gastrointestinal samples 0,1,2,3,4,5,9,10,11,12 (PacBio CLR, pbsim) | `reads_mapping.tsv.gz` (exact read origin) |
| `cami3_gut` | [CAMI III toy human gut](https://cami-challenge.org/datasets/toy-human-gut/) long reads, 20 samples = 10 subjects x 2 time points (simulated ONT R10, ~4 kb) | `reads_mapping.tsv.gz` (exact read origin); cellular species only |

* **Empirical truth (MicroBench).** Every read is mapped with minimap2 (`--secondary=no`) against the panel of *all* truth genomes of the family.
  A read counts for a species when MAPQ ≥ 20 and ≥ 50% of the read is aligned.
  Each species gets one label:
  * `positive`: an expected species with mapped reads;
  * `undetectable`: an expected species with no reads in the subsample;
  * `ambiguous`: not expected, but at least `ambiguous_min_reads` reads map to it;
  * `negative`: everything else.

  `ambiguous` mostly catches barcode crosstalk (the monocultures share a flow cell). Calling an `ambiguous` or `undetectable` species is neither a TP nor an FP.
* **CAMI II** read origins come straight from CAMISIM. OTUs are mapped to NCBI species via `metadata.tsv` and the 2026 taxdump.
* **CAMI III** read origins also come from CAMISIM (`reads_mapping.tsv.gz` in each sample archive). About half the reads are viral and some are human.
  Only Bacteria, Archaea and Fungi are scored: viral and human genomes are left out of the truth and of every shared DB,
  but their reads stay in the samples, so a tool that assigns them to a bacterium is charged with a false positive.
  Source genome files are linked to CAMISIM genome ids through their contig accessions, and taxids (CAMI's 2025-08-01 taxdump)
  are lifted to species with the 2026 taxdump. Calibration splits by **subject**, not by sample, because the two time points of
  a subject share most species: on HPC subjects S1-S3 (samples 0,1,2,7,3,5) calibrate and the other seven subjects are held out.

Not included: ZymoFecal and the MicroBench environmental samples, which have no truth. The `custom` family in `config.hpc.yaml` is a slot for other datasets with a truth table.

## Reference databases (scenarios)

| Scenario | What every tool sees |
|---|---|
| `S1` (shared, exact) | the truth genomes, plus decoys (other species of the same genera, then the same families), plus about 150 background species from unrelated families and the requested extra species (Shigella, Streptococcus). One FASTA set per family is indexed by every tool, so differences come from the algorithms, not the databases. |
| `S2` (shared, strain swap) | as S1, but every truth genome is replaced by a *different strain* of the same species where RefSeq has one. Species with no alternative strain stay as they are and are listed in `refdb/<family>/selection.tsv`. |
| `prod` (HPC) | each tool's own published DB: KAPTAIN Zenodo KMA DB, Kraken2 PlusPF, sylph GTDB r226 + fungi, Metabuli RefSeq. Metapresence maps to one representative genome per species extracted from the KAPTAIN DB, so it searches the same sequences as KAPTAIN. |

All taxids are lifted to species with one NCBI taxdump snapshot (`taxdump_url`).

## Tools, arms and scores

| Arm | Default call | Score for PR curves |
|---|---|---|
| `metapresence_lr` | `min_reads ≥ 80` and (`BER ≥ 0.8` if coverage > 0.1, else `BER ≥ 0.8` and `FUG1 ≥ 0.5`) | read fraction of genomes passing BER/FUG |
| `metapresence_v1` | same rule, v1.0 (`--unpaired`) on the same BAM | same |
| `kaptain_fdr{1,5,10,15}` | template identity ≥ KAPTAIN's FDR-specific threshold | template identity |
| `kraken2`, `kraken2_conf01` | any species-clade read (confidence 0 / 0.1) | species-clade read fraction |
| `sylph` | reported by `sylph profile` (default ANI cut-off) | adjusted ANI (permissive `-m 85` run) |
| `metabuli` | any species-clade read (`--seq-mode 3`) | species-clade read fraction |

Read-count scores are normalised per sample to fractions, so that thresholds carry across sequencing depths.

Evaluation (`workflow/scripts/evaluate.py`) is done at species rank and covers:

* precision, recall and F1 at each tool's **default** operating point;
* the same metrics at a **calibrated** threshold, chosen on the calibration samples (max F1) and applied unchanged to the held-out samples:
  * MicroBench: monocultures and mixtures calibrate, the Zymo mocks are held out;
  * CAMI: samples 0–1 calibrate in the cloud run, 0–4 on HPC;
* pooled PR curves and AUPR;
* recall per true-abundance bin;
* L1 and Bray–Curtis abundance error;
* a Metapresence parameter grid over `min_reads × BER × FUG × max_for_fug`;
* wall time, CPU time and peak RSS for each run and each DB build.

## Known caveats

* CAMI II long reads are **simulated PacBio CLR (~85–90% identity)**. k-mer tools (sylph, Kraken2) lose sensitivity at that error rate, so CAMI II favours alignment-based tools and does not represent modern ONT reads.
* Bracken is not designed for long reads. It is used for abundance only, never for presence.
* KMA 1.6.8 is used instead of KAPTAIN's documented 1.6.2, which is not on bioconda.
* Metapresence's default `min_reads = 80` was set for short reads. With 4–10 kb reads that is 0.3–0.8 Mbp of sequence, so the FUG branch of the rule rarely applies. CAMI III shows the cost (see below).
* **Cloud run only, because of RAM (15 GB):**
  * Plain `kma index` needs about 40 MB of RAM per Mbp of reference, so the cloud builds the KMA index with minimizers (`kma_index_opts: "-k 31 -m 16"`, about 9 MB/Mbp). This changes KMA's seeding but not its alignment-based template identity, which is KAPTAIN's score.
  * The shared DBs are capped at about 1 Gbp (`max_bases`). The HPC config uses KAPTAIN's default index and 2.2–2.5 Gbp DBs.
  * CAMI III runs one subject only (S8, samples 11 and 13): its cellular genomes alone are 0.88 Gbp, so its S1 DB has background
    species but no decoys, and there is no calibration split (default operating points only). All 20 samples run on HPC.
* The cloud run streams ZymoGut from SRA in 20 evenly spaced windows of consecutive reads instead of drawing a random subsample (`sra_mode: {mocks: stream}`), because the full run (35 GB) does not fit on the VM's disk.

## Cloud results: S1 (shared exact-genome database)

These are F1 scores on the **held-out** samples, pooled at species rank. "Calibrated" uses the single score threshold that maximised F1 on the calibration samples. The interactive dashboard and `results/cloud_shared_db/` have the full tables.

| Arm | MicroBench ONT default | MicroBench ONT calibrated | CAMI II CLR default | CAMI II CLR calibrated |
|---|---|---|---|---|
| metapresence_lr | 0.94 (2 FP, 2 FN) | 0.96 | **0.98** (1 FP, 4 FN) | **0.98** |
| metapresence_v1 | 0.93 | 0.94 | 0.98 | 0.98 |
| kaptain_fdr1 | 0.91 (5 FP, 2 FN) | 0.89 | 0 (no KMA hits) | 0 |
| kraken2 | 0.54 (62 FP) | 0.84 | 0.39 (344 FP) | 0.89 |
| kraken2_conf01 | 0.73 (26 FP) | 0.96 | 0 (all unclassified) | 0 |
| sylph | **0.99** (0 FP, 1 FN) | **0.97** | 0.24 (96 FN) | 0.41 |
| metabuli | 0.47 (80 FP) | 0.84 | 0.38 (361 FP) | 0.86 |

How to read this:

* **The MicroBench held-out set is small.** It has three Zymo mocks (HMW, Gut and Oral) with 36 present species in total, so one false positive moves F1 by about 0.015. On Oral, Metapresence LR, sylph and KAPTAIN FDR 1% are all perfect, and every Metapresence LR error is in the Gut mock. sylph and Metapresence LR are not separable on this alone.
* **Metapresence LR works on both read types.** It is the only arm that is near the top on ONT and also on ~87%-identity CLR. There, the k-mer tools either call nothing (KAPTAIN's cloud KMA index, Kraken2 at confidence 0.1, most of sylph) or call hundreds of false positives (Kraken2 and Metabuli at defaults).
* **The long-read changes gain little at default settings:** 0.93 to 0.94 on ONT (one false positive fewer), and the same calls on CAMI, where the metrics differ but sit far from the thresholds.
* **Metapresence LR's remaining false positives are sister species of abundant true species:**
  * *Candida dubliniensis* next to *C. albicans*;
  * *Shigella sonnei* next to *E. coli*;
  * *Bordetella parapertussis* next to *B. pertussis* on CAMI.

  BER and FUG measure how evenly reads cover a genome, so they cannot reject a sister genome that collects an even scatter of reads. `results/analysis/identity_check.md` shows that the *Candida* reads are only 80% identical to the decoy, so a relative identity filter would catch that case, but not the ~97–98% ANI pairs.
* **Its misses are below its default `min_reads = 80`:** *Salmonella* at 0.013% and *E. faecalis* at 0.002% of the Zymo gut reads.
* **Calibration rescues the k-mer classifiers**, from 0.47–0.54 to 0.84 on ONT and from 0.38–0.39 to 0.86–0.89 on CLR. But no calibrated threshold carries across datasets. Comparing ONT and CLR calibration samples:
  * Kraken2 read fraction: 0.017 vs 0.0015;
  * Metabuli: 0.017 vs 0.0035;
  * Metapresence: 0.0034 vs 0.000024.

  So calibrated F1 is an upper bound for a lab that can calibrate on its own platform and depth. Only the defaults transfer, and Metapresence's rule-based defaults transfer best.

## Cloud results: S2 (other strain of each species) and CAMI III

Held-out F1 at default settings. S1 values are repeated for comparison.

| Arm | MicroBench S1 | MicroBench S2 | CAMI II S1 | CAMI II S2 | CAMI III S1 (subject 8) |
|---|---|---|---|---|---|
| metapresence_lr | 0.94 | 0.90 (2 FP, 5 FN) | **0.98** | **0.82** (2 FP, 32 FN) | 0.70 (0 FP, 93 FN) |
| metapresence_v1 | 0.93 | **0.92** (4 FP, 2 FN) | 0.98 | 0.80 (7 FP) | 0.70 |
| kaptain_fdr1 | 0.91 | **0.92** (4 FP, 2 FN) | 0 | 0 | 0.61 |
| kaptain_fdr15 | 0.85 | 0.74 | 0 | 0 | 0.85 |
| kraken2 | 0.54 | 0.22 (248 FP) | 0.39 | 0.35 | 0.97 (13 FP) |
| kraken2_conf01 | 0.73 | 0.53 | 0 | 0 | **0.99** (0 FP, 4 FN) |
| sylph | **0.99** | 0.85 | 0.24 | 0.17 | 0.65 |
| metabuli | 0.47 | 0.15 | 0.38 | 0.33 | 0.90 |

How to read this:

* **CAMI III: Metapresence's only weakness is `min_reads`.** It has perfect precision, and it misses every species with fewer than about 90 reads and none with more (sample 11: missed species have 1–87 reads, called ones 76 or more). At 1 Gbp per sample, 40 of 94 and 53 of 105 present species are in that tail. Kraken2 and Metabuli catch them because they report single reads.
  * Grid on the same samples: F1 is 0.85 at `min_reads 10`, 0.89 at 5 and 0.97 at 1.
  * On MicroBench and CAMI II, test F1 stays at 0.93–0.98 for `min_reads` 10 to 80.
  * So a lower long-read default (about 10, or a threshold in aligned bases instead of reads) costs little on mocks and gains a lot on rich communities.
  * The CAMI III grid was tuned on its own test samples, so treat 0.97 as an upper bound.
* **The CAMI III cloud DB has no decoys** (the subject's own 0.86 Gbp of genomes plus 86 Mbp of background), so it does not test sister species. That makes it easy on the k-mer tools' precision. The HPC run, with all 7.2 Gbp of cellular genomes and decoys, is the real test.
* **CAMI III answers the CLR caveat for KAPTAIN, at least partly.** On ONT R10 it finds templates again (0.61 at FDR 1%, 0.85 at FDR 15%). Its misses are again low-abundance species.
* **S2: the long-read breadth rule pays a price under strain mismatch.** In the Zymo gut mock, Metapresence LR misses *E. coli* (20% of reads) and *F. prausnitzii* (15%).
  * With another strain as reference, only 70–78% of the genome is covered (accessory genes differ), so BER falls below 0.8.
  * v1 passes them (BER 0.83–0.94) because it counts every read's full length from its alignment start and counts secondary alignments, which inflates breadth.
  * Lowering `ber_threshold` to 0.7 recovers all three MicroBench S2 misses (F1 0.90 to 0.92) and changes nothing on S1. On CAMI II S2 it trades 4 more false positives for 0 more true species (0.82 to 0.81). So it is a judgement call that depends on how far the reference strains are from the sample, not a free gain.
* **S2 calibration on MicroBench is not meaningful.** The strain swap breaks the calibration monocultures themselves: Metapresence LR finds 10 of 45, sylph 16 of 45. These environmental isolates often have only distant RefSeq strains. A threshold learned there is worse than the default, so `presence_calibrated.tsv` should not be read for MicroBench S2.
* Pre- and post-PR #6 Metapresence give byte-identical output (`results/analysis/pr6_speedup.md`), so mixing them across these runs does not affect any presence result. Only S1 timings predate the speed-up.

## Read length by species, length cut-offs and contamination

Tables in `results/analysis/`. Everything here is MicroBench S1 (plus CAMI III for the cut-offs).

### Read length depends on species in real data

`read_length_by_species*.tsv` (script `workflow/scripts/length_by_species.py`). Effect size is
Kruskal–Wallis epsilon² (share of length-rank variance explained by species; 0 = none, 1 = all).

| Sample | epsilon² | Notes |
|---|---|---|
| ZymoGut (cells, extracted by the lab) | 0.22 | *L. fermentum* median 0.84 kb (62% of reads < 1 kb); *Bacteroides*, *Prevotella*, *Veillonella* 5.5–6.6 kb |
| ZymoOral (cells) | 0.10 | |
| ZymoHMW (supplied as DNA) | 0.04 | the lab did no extraction, so the remaining spread comes from library prep |
| CAMI III (simulated) | 0.0005 | one length model for all genomes: the simulated sets never test this |

Gram-positive species are shorter in ZymoGut (median of medians 3.4 vs 5.3 kb) but not
consistently (*C. difficile*, *Bifidobacterium* ~5 kb), and ZymoOral shows no Gram effect.
MicroBench mixtures are built from separately extracted monocultures, so their species differ
strongly in length (epsilon² 0.36–0.49).

### Length-biased mixtures (`lbmix_*`, split `lenbias`)

Six 1 Gbp mixtures from 11 usable monocultures (`config/lenbias_mixtures.tsv`): two compositions
(30% down to 0.03%) × three length models. Each source read is cut into consecutive gamma-length pieces, so every species keeps
its share of bases: `ctrl` gives every species a mean of 3 kb, `biasA` gives species-specific means of 0.7, 1.5 or 3 kb,
and `biasB` swaps 0.7 and 3 kb. Realised lengths are in `lbmix_*.composition.tsv`.

* **Detection is unchanged.** Every tool calls the same expected species in all three conditions. With bases fixed,
  coverage does not change; only read counts do, and at 1 Gbp almost every species sits far above every detection limit.
  This is a weak test of detection; a lower-depth version would put more species near the limit.
* **False positives of the k-mer tools rise with short reads** (Kraken2 96 → 116, Metabuli 130 → 176, ctrl → biasA).
  Metapresence stays at 1–3.
* **Abundance is where length bias shows** (`lenbias_abundance_error.tsv`, Bray–Curtis against base shares):

| Tool | ctrl | biasA | biasB |
|---|---|---|---|
| Kraken2 (+Bracken) | 0.076 | 0.195 | 0.207 |
| Metabuli | 0.081 | 0.175 | 0.211 |
| KAPTAIN | 0.121 | 0.110 | 0.121 |
| sylph | 0.033 | 0.037 | 0.032 |
| Metapresence LR | 0.024 | 0.046 | 0.024 |

  Read-count tools over-weight species with short reads. Metapresence's error doubles only in biasA, where the
  30% species (*E. coli*) averages 0.7 kb; the cause is not confirmed.

#### Lower depth (300, 100 and 30 Mbp read subsets of each mixture)

These test detection where it is hard. Each subset is a random set of reads from its 1 Gbp mixture, so the
fragments are identical across depths (`lenbias_depth_detection.tsv`, `_summary.tsv`, `_flips.tsv`).

* **Length bias decides only a handful of detections.** Over 4 depths × 2 compositions × 2 biased models × 11
  species, 13 detections differ from the equal-length control. They are all *Methanocaldococcus*,
  *Shewanella* or *S. bongori* at 0.03–0.1%.
* **Metapresence's `min_reads` of 80 is where read count matters.** *Methanocaldococcus* at 300 Mbp has 66 reads
  with equal lengths (missed) and 96–108 with short reads (called).
* **The low-coverage FUG rule is what Metapresence misses on.** Below 0.1× coverage a genome also needs FUG ≥ 0.5,
  and genuinely present genomes sit right around it.
  * *Shewanella* with 174 and 433 reads (FUG 0.4999 and 0.35) and *S. bongori* with 145 and 230 reads (FUG 0.4999 and 0.40) are missed.
  * Called rare genomes have FUG 0.52–0.62.
  * Dropping the FUG rule does not pay: on these mixtures it gains 8 species and adds 15 false positives
    (F1 0.899 → 0.888 at `min_reads` 80). The default is the best combination tested.
* **Short reads make sister-species false positives worse.** With *E. coli* (30%) at a 0.7 kb mean, its reads spread onto
  *Shigella sonnei* (2523 reads, 0.15× coverage, BER 0.82; 122 reads with equal lengths). Above 0.1× only BER is required,
  so it is called. That accounts for Metapresence's 1–2 extra false positives under length model A.
* **sylph's flips go both ways** (one gain, one loss, each with more reads under bias): sampling noise at its limit,
  not a length effect.
* **k-mer tools lose precision under length bias at every depth.** False positives versus equal lengths: Metabuli
  15 → 30 at 30 Mbp, Kraken2 conf 0.1 4 → 7, KAPTAIN FDR 15% 16 → 26.
* **Small numbers.** About 6 near-limit species slots per mixture means these are counts of individual species, not rates.

### Read-length cut-offs (scenarios `S1_L500`, `S1_L750`, `S1_L1000`, `S1_L1500`)

Reads are filtered after subsampling, and truth stays the unfiltered truth (`length_cutoff_summary.tsv`;
reads and bases kept per sample are in `length_cutoff_retained.tsv`). Pooled F1 at default settings:

| Arm | Test 0 / 500 / 1000 / 1500 | lenbias 0 / 500 / 1000 / 1500 | Calibration 0 / 500 / 1500 |
|---|---|---|---|
| metapresence_lr | 0.94 / 0.94 / 0.96 / 0.96 | 0.93 / 0.96 / 0.94 / **0.91** | 0.95 / 0.95 / 0.94 |
| sylph | 0.99 / 0.99 / 0.99 / 0.99 | 1.00 / 1.00 / 0.99 / 0.99 | 0.99 / 0.98 / 0.98 |
| kaptain_fdr1 | 0.91 / 0.91 / 0.91 / 0.91 | 0.90 / 0.90 / 0.88 / 0.87 | 0.86 / 0.87 / 0.87 |
| kraken2_conf01 | 0.74 / 0.77 / 0.82 / 0.83 | 0.64 / **0.92** / 0.92 / 0.94 | 0.41 / **0.71** / 0.73 |
| kraken2 | 0.54 / 0.57 / 0.61 / 0.64 | 0.30 / 0.31 / 0.34 / 0.37 | 0.18 / 0.22 / 0.23 |
| metabuli | 0.47 / 0.54 / 0.62 / 0.65 | 0.23 / 0.25 / 0.27 / 0.31 | 0.21 / 0.25 / 0.27 |

* **CAMI III does not move** (F1 changes of 0.01 or less): its simulated reads lose 2% at 500 bp and 8% at 1500 bp.
* **A cut-off is a false-positive filter for the k-mer tools.** Most of the gain comes at 500 bp: the four
  degraded monocultures (*Zymomonas*, *Sagittula*, *Burkholderia*, *Sphaerotilus*) keep only 0.6–34% of their
  reads, mostly ~100 bp non-target fragments. Kraken2 conf 0.1 calibration FPs drop 130 → 36.
* **Metapresence and sylph barely need it** and pay for it at 1000 bp and above. Metapresence LR loses the rare
  short-read species: *Methanocaldococcus* (0.03%, median 0.65–0.9 kb) and *Shewanella* in biasA (0.1%, median 0.5 kb).
  KAPTAIN FDR 1% loses *Shewanella* and *S. bongori* at 0.1%. KAPTAIN FDR 15% gains false positives in lenbias
  at 1000 bp and above (33 → 50).
* A 500–750 bp cut-off is free for every tool; 1000 bp and above starts to cost rare short-fragment species.

### Contamination

Truth maps reads to the truth genomes only, so DNA from an organism outside the truth set is never identified,
and a tool that reports a real contaminant is charged a false positive. Barcode crosstalk is already scored
`ambiguous`. `workflow/scripts/contamination_screen.py` re-maps every species called as a false positive at
default settings (765 sample × species pairs) against the truth genomes plus all of that species' DB genomes. It labels
each as crosstalk (a truth-panel species), contaminant, contaminant_relative (a real organism whose closest DB species is this one),
or not_supported (`contamination_screen.tsv`). Identity is estimated from minimizer hits (`frac^(1/15)`).

* **Real contaminants:**
  * an *Achromobacter* sp. (~91% identity to *A. anxifer*) in the *Desulfobacca* monoculture: 77% of its long unassigned reads;
  * a *Stenotrophomonas* sp. (~86% to *S. mori*) in *Thermanaerovibrio*;
  * both carry over into mixes 1–2 and the lbmix mixtures;
  * a *B. cereus*-group species in ZymoHMW (57 reads, ~97% identity, even coverage).
* **Not contamination:**
  * *Sphaerotilus sulfidivorans* in the *Sphaerotilus* monoculture has 97% identity but very uneven coverage (BER 0.49), so it is probably reference mismatch;
  * *Candida dubliniensis* in ZymoGut is *C. albicans* reads: about half of the long *C. albicans* reads fail the truth assignment, so its truth read count is low (its label is still correct);
  * yeast reads in most monocultures are probably crosstalk from the Zymo samples.
* **Effect on scoring** (`evaluate.py --contaminants`, `contamination_effect.tsv`): Metapresence LR calibration FPs go
  4 → 1 (F1 0.946 → 0.978) and v1 6 → 2. Other tools change by at most 4 FPs. Test-split results are
  unchanged apart from single FPs. Contaminants are scored as neither TP nor FP, so sylph, which calls none of
  them, is not penalised for missing them.
* `unassigned_reads.tsv`: reads that map to no truth genome. The four degraded monocultures are 58–99% unassigned. All
  four are calibration samples. Re-learning the calibrated thresholds without them, scored on the same 3 Zymo test
  samples (`calibration_without_degraded.tsv`), mainly changes the k-mer tools. The junk reads had pushed their
  thresholds up about 10-fold: Kraken2 and Metabuli go from 10 to 3 FN, and test F1 from 0.84 to 0.96.
  Metapresence LR is nearly unchanged (0 → 1 FP, F1 0.957 → 0.943), and sylph and KAPTAIN do not change.
  With only 3 test samples this is indicative, not conclusive.

#### Do simulated samples have fewer false positives?

The hypothesis: CAMI reads are simulated and carry no lab DNA, so apart from misclassification they should give
fewer false positives than MicroBench. Raw FP counts cannot test this, because they point the other way for
reasons that have nothing to do with contamination. At default settings on S1, Kraken2 makes 113 FPs per CAMI II
sample against 21 per MicroBench sample. The causes are CLR reads at ~87% identity, 50–100 species per sample
against 1–20, and other samples' truth genomes in the DB.

`workflow/scripts/fp_origin.py` puts every default FP in the first category that explains it:
1. confirmed contaminant (the screen above);
2. MicroBench crosstalk: a species expected in another sample;
3. CAMI other-sample genome;
4. same genus as a present species;
5. same family as a present species;
6. unrelated.

Categories 1, 2 and 6 are where lab DNA can land ("lab-type"). Categories 3–5 can only be misclassification.
The test compares lab-type FPs per sample, intact MicroBench (17 samples) minus each CAMI set, with a bootstrap over
samples (`fp_origin_test.tsv`). It is repeated with only FPs backed by at least 20 or 100 reads, because real
DNA gives many reads and k-mer noise gives a few. The four degraded monocultures are kept apart. S1 results:

| Tool | Lab-type FP/sample, MicroBench / CAMI II / CAMI III | Same, ≥ 100 reads only | Verdict |
|---|---|---|---|
| Metapresence LR | 0.18 / 0 / 0 (diff 0.00 to 0.35) | 0.18 / 0 / 0 | supported, but small: 3 FPs in 17 samples, all confirmed contaminants |
| Metapresence v1 | 0.35 / 0 / 0 (0.12 to 0.59) | 0.24 / 0 / 0 | supported |
| KAPTAIN FDR 15% | 1.35 / calls nothing / 0 (0.59 to 2.24) | 0.12 / – / 0 | supported vs CAMI III; CAMI II not testable (no calls at all) |
| Kraken2 conf 0.1 | 5.29 / calls nothing / 0 (3.6 to 6.9) | 0.12 / – / 0 | supported vs CAMI III; CAMI II not testable |
| Kraken2 | 16.3 / 47.6 / 2.5 | 0.41 / 0 / 0 (0.18 to 0.65) | reversed vs CAMI II at any read support; supported for well-backed FPs |
| Metabuli | 15.2 / 49.4 / 14.5 | 0.24 / 10.4 / 0 | reversed vs CAMI II even at ≥ 100 reads; no difference vs CAMI III until ≥ 20 reads |
| sylph | 0 / 0 / 0 | 0 / 0 / 0 | not testable: no FPs anywhere |

* **The hypothesis holds only for well-supported calls.** Most lab-type FPs from the k-mer tools are
  "unrelated" species with a median of 1–5 reads. They are as common in simulated CAMI II as in MicroBench, so
  they are classification noise, not lab DNA. Above 100 reads, every MicroBench lab-type FP is a confirmed
  contaminant or crosstalk, and CAMI has none except Metabuli on CAMI II.
* **Metabuli on CAMI II** places 400–515 reads on the same unrelated high-GC Actinomycetota
  (*Streptomyces lavendulocolor*, *Actinomadura chokoriensis*, *Patulibacter minatonensis*) in every sample. That
  repetition points to systematic misclassification of CLR reads, not contamination, which simulated data cannot have.
  It could not be confirmed from read origins: the CAMI II reads were deleted to free disk space.
* **Degraded monocultures** are where lab artefacts dominate. Kraken2 assigns 36,000–97,000 reads to *E. coli* and
  hundreds to thousands to yeasts (*Candida*, *Kluyveromyces*, *Saccharomyces*) in each one: about 6.8 lab-type
  FPs with ≥ 100 reads per sample. These short reads are probably carry-over from the Zymo samples. Metapresence
  makes no FPs in these samples, because it does not call genomes from so few aligned bases.
* **Effect size:** the real-minus-simulated difference in contamination-like FPs is at most about 0.2–0.6 per sample
  for tools that call anything on both. That is too small to explain the gap in precision between datasets: CAMI II
  precision is driven by misclassification, MicroBench precision partly by real contaminants.
* **Caveats:**
  * CAMI III has 2 samples in the cloud run.
  * The DBs differ: decoys 136 / 11 / 0 for MicroBench / CAMI II / CAMI III cloud, and 42–46 background genomes in all.
  * The categories are taxonomic. A MicroBench "unrelated" FP could still be misclassification, and a CAMI "same
    family" FP could only ever be misclassification.
  * The planned read-origin control was not run. Metapresence and sylph have no CAMI lab-type FPs to trace. The
    CAMI III FPs from Kraken2 and Metabuli have 1–5 reads each. The CAMI II reads are gone.

## Layout

```
config/            run configs, sample tables, truth compositions
profiles/          local and SLURM Snakemake profiles
workflow/Snakefile
workflow/rules/    data, refdb (shared), refdb_production, truth, tools, evaluate
workflow/scripts/  download, DB selection/build, truth, parsers, evaluation
workflow/envs/     one pinned conda env per tool
workflow/resources/metapresence_v1.0.py
results/<run>/     summary tables (committed)
```

Approximate HPC resources: the CAMI III shared DB holds all 7.2 Gbp of cellular source genomes; KAPTAIN's default `kma index` needs ~40 MB RAM per Mbp, i.e. ~300 GB for it. On smaller nodes set `kma_index_opts: "-k 31 -m 16"` (~65 GB) and say so when reporting. Further: the KAPTAIN production DB is 87 GB compressed and KMA needs ~150 GB RAM. Kraken2 PlusPF needs ~80 GB RAM, or set `kraken2_memory_mapping: true`. Full-depth MicroBench reads take ~110 Gbp and CAMI II ~50 Gbp. Plan ~1.5 TB of scratch.
