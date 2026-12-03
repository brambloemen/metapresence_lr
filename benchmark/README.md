# Long-read species-presence benchmark

Benchmarks **Metapresence in long-read mode** (`metapresence.py --long_reads`, this repository) against
**KAPTAIN** (KMA), **Kraken2** (+Bracken), **sylph** and **Metabuli** on Oxford Nanopore (MicroBench) and
simulated PacBio CLR (CAMI II) data, with ground truth.
Metapresence v1.0 (`--unpaired`, commit 11af7b3) runs on the same alignments, so the effect of the long-read changes can be measured.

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

* **Empirical truth (MicroBench).** Every read is mapped with minimap2 (`--secondary=no`) against the panel of *all* truth genomes of the family.
  A read counts for a species when MAPQ ≥ 20 and ≥ 50% of the read is aligned.
  Each species gets one label:
  * `positive`: an expected species with mapped reads;
  * `undetectable`: an expected species with no reads in the subsample;
  * `ambiguous`: not expected, but at least `ambiguous_min_reads` reads map to it;
  * `negative`: everything else.

  `ambiguous` mostly catches barcode crosstalk (the monocultures share a flow cell). Calling an `ambiguous` or `undetectable` species is neither a TP nor an FP.
* **CAMI II** read origins come straight from CAMISIM. OTUs are mapped to NCBI species via `metadata.tsv` and the 2026 taxdump.

Not included: ZymoFecal and the MicroBench environmental samples, which have no truth. CAMI III gut is also left out because it is login-gated and has no public gold standard yet. The `custom` family in `config.hpc.yaml` is a slot for adding it later.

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
* The cloud run streams ZymoGut from SRA in 20 evenly spaced windows of consecutive reads instead of drawing a random subsample (`sra_mode: {mocks: stream}`), because the full run (35 GB) does not fit on the VM's disk.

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

Approximate HPC resources: the KAPTAIN production DB is 87 GB compressed and KMA needs ~150 GB RAM. Kraken2 PlusPF needs ~80 GB RAM, or set `kraken2_memory_mapping: true`. Full-depth MicroBench reads take ~110 Gbp and CAMI II ~50 Gbp. Plan ~1.5 TB of scratch.
