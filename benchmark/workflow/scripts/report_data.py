#!/usr/bin/env python3
"""Bundle the benchmark's evaluation into small JSON files ({rows, meta}) for the results dashboard.

  pooled       precision / recall / F1 pooled over samples, per family, scenario, tool, split and operating point
  pr           precision-recall curves (score threshold sweep, pooled), thinned to <= 80 points per curve
  recall_bins  detected / present species per true-abundance bin (default and calibrated calls)
  errors       every false-positive and false-negative species call at the default operating point
  mp_genomes   genome-level Metapresence metrics (coverage, BER, FUG1, reads) labelled against the truth
  resources    wall time per Gbp of reads and peak memory per tool step
With --analysis (benchmark/results/analysis), also:
  cutoffs        pooled precision / recall / F1 per minimum read length (scenarios S1_L<n>; 0 = no filter)
  lenbias        detection of every expected species in the length-biased mixtures, per depth and length model
  readlen        read-length quantiles per species in each real sample, with the per-sample effect size
  contamination  verified contaminants, the effect of relabelling them, and reads assigned to no truth genome
  fp_origin      false positives per sample by origin category and dataset (MicroBench split into intact and
                 degraded samples), at three minimum read supports, plus the real-vs-simulated test rows
Inputs are the pipeline's eval/ tables plus parsed/ and truth/ under the work directory.
"""
import argparse
import glob
import gzip
import json
import os

import numpy as np
import pandas as pd

TOOL_ORDER = ["metapresence_lr", "metapresence_v1", "kaptain_fdr1", "kaptain_fdr5", "kaptain_fdr10", "kaptain_fdr15",
              "kraken2", "kraken2_conf01", "sylph", "metabuli"]


def recs(df, sig=4):
    """Records with floats kept to `sig` significant digits (abundances go down to 1e-6)."""
    df = df.copy().replace([np.inf, -np.inf], np.nan)
    for c in df.select_dtypes("float").columns:
        df[c] = [float(f"{v:.{sig}g}") if pd.notna(v) else None for v in df[c]]
    return json.loads(df.replace({np.nan: None}).to_json(orient="records", double_precision=15))


def pooled(df, keys):
    g = df.groupby(keys)[["tp", "fp", "fn"]].sum().reset_index()
    g["precision"] = g.tp / (g.tp + g.fp).where(g.tp + g.fp > 0)
    g["precision"] = g.precision.fillna(1.0)
    g["recall"] = (g.tp / (g.tp + g.fn).where(g.tp + g.fn > 0)).fillna(0.0)
    s = g.precision + g.recall
    g["f1"] = (2 * g.precision * g.recall / s.where(s > 0)).fillna(0.0)
    return g


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--eval", required=True)
    ap.add_argument("--workdir", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--min-genome-reads", type=int, default=3)
    ap.add_argument("--analysis", default=None, help="benchmark/results/analysis, for the read-length views")
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    code = open(__file__).read()
    E = lambda f: pd.read_csv(os.path.join(a.eval, f), sep="\t")
    out = {}

    d, c = E("presence_default.tsv"), E("presence_calibrated.tsv")
    d["op"], c["op"] = "default", "calibrated"
    ps = pd.concat([d, c], ignore_index=True)
    p = pooled(ps, ["family", "scenario", "tool", "split", "op"])
    thr = c.groupby(["family", "scenario", "tool"]).threshold.first().rename("calibrated_threshold").reset_index()
    p = p.merge(thr, how="left")
    out["pooled"] = p

    pr = E("pr_curves.tsv")
    thin = []
    for _, g in pr.groupby(["family", "scenario", "tool", "split"]):
        g = g.sort_values("threshold", ascending=False)
        if len(g) > 80:
            g = g.iloc[np.unique(np.linspace(0, len(g) - 1, 80).astype(int))]
        thin.append(g)
    out["pr"] = pd.concat(thin)[["family", "scenario", "tool", "split", "threshold", "precision", "recall", "f1"]]

    rba = E("recall_by_abundance.tsv")
    out["recall_bins"] = rba.groupby(["family", "scenario", "tool", "split", "bin"])[
        ["n_pos", "det_default", "det_calibrated"]].sum(min_count=1).reset_index()

    # truth tables
    truth = pd.concat([pd.read_csv(f, sep="\t", dtype={"species_taxid": str})
                       for f in glob.glob(os.path.join(a.workdir, "truth", "*", "*.tsv")) if not f.endswith("summary.tsv")])
    lab = {(s, t): l for s, t, l in zip(truth["sample"], truth.species_taxid, truth.label)}
    tab = {(s, t): v for s, t, v in zip(truth["sample"], truth.species_taxid, truth.abund_seq)}
    tname = {(s, t): n for s, t, n in zip(truth["sample"], truth.species_taxid, truth.species_name)}
    split_of = ps.drop_duplicates(["family", "sample"]).set_index(["family", "sample"]).split.to_dict()

    # errors at the default operating point
    rows = []
    for f in glob.glob(os.path.join(a.workdir, "parsed", "*", "*", "*", "*.tsv")):
        if f.endswith(".genomes.tsv"):
            continue
        fam, scen, tool = f.split("/")[-4:-1]
        s = os.path.basename(f)[:-4]
        if (fam, s) not in split_of:
            continue
        x = pd.read_csv(f, sep="\t", dtype={"species_taxid": str})
        called = x[x.called == 1]
        for r in called.itertuples():
            l = lab.get((s, r.species_taxid), "negative")
            if l in ("negative", "ambiguous"):
                rows.append(dict(family=fam, scenario=scen, tool=tool, sample=s, split=split_of[(fam, s)],
                                 kind="FP" if l == "negative" else "ambiguous", species=r.species_name, reads=int(r.n_reads),
                                 true_abundance=tab.get((s, r.species_taxid))))
        cset = set(called.species_taxid)
        for (ts, tt), l in lab.items():
            if ts == s and l == "positive" and tt not in cset:
                rows.append(dict(family=fam, scenario=scen, tool=tool, sample=s, split=split_of[(fam, s)], kind="FN",
                                 species=tname[(ts, tt)], reads=None, true_abundance=tab.get((ts, tt))))
    out["errors"] = pd.DataFrame(rows)

    # genome-level Metapresence metrics
    gens = []
    for f in glob.glob(os.path.join(a.workdir, "parsed", "*", "*", "metapresence_*", "*.genomes.tsv")):
        fam, scen, tool = f.split("/")[-4:-1]
        s = os.path.basename(f)[: -len(".genomes.tsv")]
        if (fam, s) not in split_of:
            continue
        g = pd.read_csv(f, sep="\t", dtype={"species_taxid": str})
        g = g[g.read_count >= a.min_genome_reads].copy()
        g["label"] = [{"positive": "TP", "undetectable": "TP", "ambiguous": "ambiguous"}.get(lab.get((s, t)), "FP")
                      for t in g.species_taxid]
        g["family"], g["scenario"], g["tool"], g["sample"], g["split"] = fam, scen, tool, s, split_of[(fam, s)]
        gens.append(g)
    gg = pd.concat(gens, ignore_index=True)
    gg["FUG1"] = pd.to_numeric(gg.FUG1, errors="coerce")
    out["mp_genomes"] = gg[["family", "scenario", "tool", "sample", "split", "genome_id", "species_taxid", "coverage",
                            "BER", "FUG1", "read_count", "called", "label"]]

    # resources: seconds per Gbp of reads, peak RSS
    gbp = {}
    for f in glob.glob(os.path.join(a.workdir, "truth", "*", "*.summary.tsv")):
        x = pd.read_csv(f, sep="\t")
        gbp[x["sample"].iloc[0]] = x.total_bases.iloc[0] / 1e9
    res = []
    for f in glob.glob(os.path.join(a.workdir, "benchmarks", "*", "*", "*", "*.tsv")):
        fam, scen, step = f.split("/")[-4:-1]
        if fam == "build":
            continue
        s = os.path.basename(f)[:-4]
        b = pd.read_csv(f, sep="\t")
        res.append(dict(family=fam, scenario=scen, step=step, sample=s, seconds=b.s.iloc[0], max_rss_mb=b.max_rss.iloc[0],
                        gbp=gbp.get(s, np.nan)))
    r = pd.DataFrame(res)
    r = r.groupby(["family", "scenario", "step"]).agg(seconds=("seconds", "sum"), gbp=("gbp", "sum"),
                                                     max_rss_mb=("max_rss_mb", "max"), runs=("sample", "count")).reset_index()
    r["seconds_per_gbp"] = r.seconds / r.gbp
    builds = []
    for f in glob.glob(os.path.join(a.workdir, "benchmarks", "build", "*", "*", "*.tsv")):
        fam, scen = f.split("/")[-3:-1]
        b = pd.read_csv(f, sep="\t")
        builds.append(dict(family=fam, scenario=scen, step=os.path.basename(f)[:-4] + "_build", seconds=b.s.iloc[0],
                           max_rss_mb=b.max_rss.iloc[0]))
    out["resources"] = pd.concat([r, pd.DataFrame(builds)], ignore_index=True)

    if a.analysis:
        A = lambda f: pd.read_csv(os.path.join(a.analysis, f), sep="\t")
        # cut-offs: S1 (0 bp) and S1_L<n>, default operating point, pooled per family and split
        d0 = d[d.scenario.str.fullmatch(r"S1(_L[0-9]+)?")].copy()
        d0["cutoff_bp"] = d0.scenario.str.extract(r"_L([0-9]+)")[0].fillna("0").astype(int)
        have = set(d0.loc[d0.cutoff_bp > 0, "family"])
        d0 = d0[d0.family.isin(have) & ~d0["sample"].str.contains(r"_[0-9]+M$")]
        out["cutoffs"] = pooled(d0, ["family", "split", "tool", "cutoff_bp"])
        # length-biased mixtures by depth
        lb = A("lenbias_depth_detection.tsv")
        out["lenbias"] = lb[["tool", "depth_mbp", "composition", "condition", "species_name", "fraction", "median_bp",
                             "reads", "label", "called"]]
        # read length per species in the real (non-mixture) samples
        rl = A("read_length_by_species.tsv")
        eps = A("read_length_by_species_test.tsv")[["sample", "epsilon2"]]
        rl = rl[rl["sample"].str.match(r"^(zymo_|cami3_)")].merge(eps, on="sample", how="left")
        out["readlen"] = rl[["sample", "species_name", "envelope", "n_reads", "p10_bp", "median_bp", "p90_bp",
                             "frac_lt1000", "epsilon2"]]
        # contamination: verified organisms and the effect of not counting them as false positives
        cs = A("contamination_screen.tsv")
        cs = cs[cs.verdict.str.startswith("contaminant")][["sample", "species_name", "reads", "est_identity", "BER",
                                                           "verdict", "tools"]]
        cs["tools"] = cs.tools.str.count(",") + 1
        ce = A("contamination_effect.tsv")
        ce["kind"], cs["kind"] = "effect", "organism"
        out["contamination"] = pd.concat([cs, ce], ignore_index=True)
        # false-positive origin: FPs per sample by category, per dataset group and minimum read support
        fo = A("fp_origin.tsv")
        fs = A("fp_origin_summary.tsv")
        degraded = {"mono_zymomonas", "mono_sagittula", "mono_burkholderia", "mono_sphaerotilus"}
        fo["group"] = fo.family
        fo.loc[(fo.family == "microbench") & fo["sample"].isin(degraded), "group"] = "microbench_degraded"
        ns = fs.drop_duplicates(["family", "scenario", "tool"]).set_index(["family", "scenario", "tool"]).n_samples
        rows = []
        for (fam, scen, tool), n in ns.items():
            groups = [("microbench", n - len(degraded)), ("microbench_degraded", len(degraded))] \
                if fam == "microbench" else [(fam, n)]
            for g, ng in groups:
                sub = fo[(fo.group == g) & (fo.scenario == scen) & (fo.tool == tool)]
                for minr in (0, 20, 100):
                    for cat, k in sub[sub.n_reads >= minr].category.value_counts().items():
                        rows.append(dict(kind="bar", group=g, scenario=scen, tool=tool, min_reads=minr,
                                         category=cat, n_samples=ng, fp_per_sample=k / ng))
        ft = A("fp_origin_test.tsv")
        ft = ft[ft.real_set == "no_degraded"][["scenario", "tool", "min_reads", "simulated", "informative",
                                                "real_wetlab_per_sample", "sim_wetlab_per_sample", "diff",
                                                "ci_lo", "ci_hi"]].assign(kind="test")
        out["fp_origin"] = pd.concat([pd.DataFrame(rows), ft], ignore_index=True)

    # Length cut-off scenarios (S1_L<n>) are shown only in the cut-off view, not in the main per-database views
    for k in ["pooled", "pr", "recall_bins", "errors", "mp_genomes"]:
        out[k] = out[k][~out[k].scenario.astype(str).str.contains(r"_L[0-9]+$")]

    for k, df in out.items():
        with open(os.path.join(a.outdir, f"{k}.json"), "w") as fh:
            json.dump({"rows": recs(df), "meta": [
                {"label": "report_data.py", "value": code, "type": "code", "lang": "python"},
                {"label": "Input", "value": "eval/*.tsv, parsed/, truth/ and benchmarks/ of the benchmark work directory"},
                {"label": "Pipeline", "value": "github.com/brambloemen/metapresence_lr, benchmark/ (Snakemake)"}]},
                fh, separators=(",", ":"), allow_nan=False)
        print(k, len(df))


if __name__ == "__main__":
    main()
