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
* Metapresence's default `min_reads = 80` was set for short reads. With 10 kb reads that is about 0.1× coverage, so the FUG branch of the rule rarely applies. The grid and calibrated results show what that costs.
* **Cloud run only, because of RAM (15 GB):**
  * Plain `kma index` needs about 40 MB of RAM per Mbp of reference, so the cloud builds the KMA index with minimizers (`kma_index_opts: "-k 31 -m 16"`, about 9 MB/Mbp). This changes KMA's seeding but not its alignment-based template identity, which is KAPTAIN's score.
  * The shared DBs are capped at about 1 Gbp (`max_bases`). The HPC config uses KAPTAIN's default index and 2.2–2.5 Gbp DBs.
  * CAMI III runs one subject only (S8, samples 11 and 13): its cellular genomes alone are 0.88 Gbp, so its S1 DB has background
    species but no decoys, and there is no calibration split (default operating points only). All 20 samples run on HPC.
* The cloud run streams ZymoGut from SRA in 20 evenly spaced windows of consecutive reads instead of drawing a random subsample (`sra_mode: {mocks: stream}`), because the full run (35 GB) does not fit on the VM's disk.

## Cloud results so far (S1, shared exact-genome database)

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
