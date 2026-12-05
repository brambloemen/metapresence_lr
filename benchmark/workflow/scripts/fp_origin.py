#!/usr/bin/env python3
"""Where do false positives come from? A test of whether real (MicroBench) samples carry more
contamination-like false positives than simulated (CAMI) ones.

Every default-setting false positive (called species with truth label 'negative') gets one category,
first match wins:
  contaminant         confirmed organism outside the truth genomes (contamination screen, MicroBench only)
  crosstalk           a species expected in another MicroBench sample (barcode crosstalk below the
                      ambiguous threshold)
  other_sample_truth  CAMI: a species present in another sample of the same dataset
  sister              shares a genus with a species present in the sample (misclassification)
  same_family         shares a family with a species present in the sample
  distant             no shared family: where unexplained wet-lab DNA would land; in simulated data only
                      misclassification onto unrelated genomes can put calls here
Present = truth label positive or undetectable.

Outputs (in --out-dir):
  fp_origin.tsv          one row per false positive
  fp_origin_summary.tsv  per dataset x scenario x tool x category: FPs per sample and per Gbp, median reads
  fp_origin_test.tsv     per tool: wet-lab-type FPs (contaminant + crosstalk + distant) per sample, real minus
                         simulated, with a bootstrap 95% interval over samples; repeated for FPs with at least
                         20 and 100 reads (min_reads) and with the degraded MicroBench monocultures left out
                         (real_set); informative = the tool calls any species at all on the simulated set
"""
import argparse
import glob
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from taxonomy import Taxonomy  # noqa: E402

WETLAB = ["contaminant", "crosstalk", "distant"]
DEGRADED = {"mono_zymomonas", "mono_sagittula", "mono_burkholderia", "mono_sphaerotilus"}
CATS = ["contaminant", "crosstalk", "other_sample_truth", "sister", "same_family", "distant"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workdir", required=True)
    ap.add_argument("--taxdump", required=True)
    ap.add_argument("--contam", nargs="*", default=[])
    ap.add_argument("--scenarios", nargs="+", default=["S1", "S2"])
    ap.add_argument("--exclude", default=r"^lbmix_", help="regex of samples to leave out")
    ap.add_argument("--boot", type=int, default=2000)
    ap.add_argument("--out-dir", required=True)
    a = ap.parse_args()
    W = a.workdir
    tax = Taxonomy(a.taxdump, load_names=False)

    truth = pd.concat([pd.read_csv(f, sep="\t", dtype={"species_taxid": str})
                       for f in glob.glob(f"{W}/truth/*/*.tsv") if not f.endswith("summary.tsv")])
    truth = truth[~truth["sample"].str.contains(a.exclude)]
    gbp = {}
    for f in glob.glob(f"{W}/truth/*/*.summary.tsv"):
        x = pd.read_csv(f, sep="\t")
        gbp[x["sample"].iloc[0]] = x.total_bases.iloc[0] / 1e9
    lab = {(s, t): l for s, t, l in zip(truth["sample"], truth.species_taxid, truth.label)}
    present = truth[truth.label.isin(["positive", "undetectable"])].groupby("sample").species_taxid.apply(set).to_dict()
    expected = truth[truth.label == "positive"]
    fam_of_sample = {}
    contam = set()
    for f in a.contam:
        c = pd.read_csv(f, sep="\t", dtype={"species_taxid": str})
        contam |= set(zip(c.loc[c.verdict.str.startswith("contaminant"), "sample"],
                          c.loc[c.verdict.str.startswith("contaminant"), "species_taxid"]))

    gcache, fcache = {}, {}
    genus = lambda t: gcache.setdefault(t, tax.genus(t))
    family = lambda t: fcache.setdefault(t, tax.ancestor_at(t, "family"))

    rows, nsamp, ncalled = [], {}, {}
    for fam_dir in sorted(glob.glob(f"{W}/parsed/*")):
        fam = os.path.basename(fam_dir)
        fam_samples = set(truth.loc[truth["sample"].str.startswith(("cami2_gut", "cami3_gut")) if fam.startswith("cami") else
                                    ~truth["sample"].str.startswith(("cami2_gut", "cami3_gut")), "sample"])
        # species expected in each sample of this family, for crosstalk / other-sample truth
        exp_by = expected[expected["sample"].isin(fam_samples)].groupby("species_taxid")["sample"].apply(set).to_dict()
        for scen in a.scenarios:
            for f in glob.glob(f"{fam_dir}/{scen}/*/*.tsv"):
                if f.endswith(".genomes.tsv"):
                    continue
                tool = f.split("/")[-2]
                s = os.path.basename(f)[:-4]
                if pd.Series([s]).str.contains(a.exclude).iloc[0] or s not in present:
                    continue
                nsamp.setdefault((fam, scen, tool), set()).add(s)
                x = pd.read_csv(f, sep="\t", dtype={"species_taxid": str})
                ncalled[(fam, scen, tool)] = ncalled.get((fam, scen, tool), 0) + int((x.called == 1).sum())
                for r in x[x.called == 1].itertuples():
                    sp = r.species_taxid
                    if lab.get((s, sp), "negative") != "negative":
                        continue
                    others = exp_by.get(sp, set()) - {s}
                    pres = present.get(s, set())
                    g, fa = genus(sp), family(sp)
                    if (s, sp) in contam:
                        cat = "contaminant"
                    elif others and fam == "microbench":
                        cat = "crosstalk"
                    elif others:
                        cat = "other_sample_truth"
                    elif g and any(genus(p) == g for p in pres):
                        cat = "sister"
                    elif fa and any(family(p) == fa for p in pres):
                        cat = "same_family"
                    else:
                        cat = "distant"
                    rows.append(dict(family=fam, scenario=scen, tool=tool, sample=s, species_taxid=sp,
                                     species_name=r.species_name, n_reads=r.n_reads, category=cat))
    fp = pd.DataFrame(rows)
    os.makedirs(a.out_dir, exist_ok=True)
    fp.to_csv(os.path.join(a.out_dir, "fp_origin.tsv"), sep="\t", index=False)

    # summary per dataset x scenario x tool x category (all categories, zeros included)
    summ = []
    for (fam, scen, tool), ss in nsamp.items():
        n, g = len(ss), sum(gbp.get(s, np.nan) for s in ss)
        sub = fp[(fp.family == fam) & (fp.scenario == scen) & (fp.tool == tool)]
        for cat in CATS:
            c = sub[sub.category == cat]
            summ.append(dict(family=fam, scenario=scen, tool=tool, category=cat, n_samples=n, fp=len(c),
                             fp_per_sample=len(c) / n, fp_ge20_per_sample=(c.n_reads >= 20).sum() / n,
                             fp_ge100_per_sample=(c.n_reads >= 100).sum() / n, fp_per_gbp=len(c) / g if g else np.nan,
                             median_reads=float(c.n_reads.median()) if len(c) else np.nan))
    summ = pd.DataFrame(summ)
    summ.to_csv(os.path.join(a.out_dir, "fp_origin_summary.tsv"), sep="\t", index=False)

    # test: wet-lab-type FPs per sample, MicroBench (real) minus each CAMI dataset (simulated)
    rng = np.random.default_rng(1)
    tests = []
    for scen in a.scenarios:
        for tool in sorted(fp.tool.unique()):
            for minr in (0, 20, 100):
                def per_sample(fam, drop=()):
                    ss = sorted(set(nsamp.get((fam, scen, tool), [])) - set(drop))
                    sub = fp[(fp.family == fam) & (fp.scenario == scen) & (fp.tool == tool) & (fp.n_reads >= minr)]
                    w = sub[sub.category.isin(WETLAB)].groupby("sample").size()
                    al = sub.groupby("sample").size()
                    return np.array([w.get(s, 0) for s in ss], float), np.array([al.get(s, 0) for s in ss], float)
                for real_set, drop in (("all", ()), ("no_degraded", DEGRADED)):
                    real, real_all = per_sample("microbench", drop)
                    if not len(real):
                        continue
                    for sim in ["cami2_gut", "cami3_gut"]:
                        simv, sim_all = per_sample(sim)
                        if not len(simv):
                            continue
                        boot = [rng.choice(real, len(real)).mean() - rng.choice(simv, len(simv)).mean()
                                for _ in range(a.boot)]
                        tests.append(dict(
                            scenario=scen, tool=tool, min_reads=minr, real_set=real_set, simulated=sim,
                            informative=ncalled.get((sim, scen, tool), 0) > 0, n_real=len(real), n_sim=len(simv),
                            real_wetlab_per_sample=real.mean(), sim_wetlab_per_sample=simv.mean(),
                            diff=real.mean() - simv.mean(), ci_lo=np.percentile(boot, 2.5),
                            ci_hi=np.percentile(boot, 97.5),
                            real_all_per_sample=real_all.mean(), sim_all_per_sample=sim_all.mean(),
                            real_wetlab_share=real.sum() / real_all.sum() if real_all.sum() else np.nan,
                            sim_wetlab_share=simv.sum() / sim_all.sum() if sim_all.sum() else np.nan))
    t = pd.DataFrame(tests)
    t.to_csv(os.path.join(a.out_dir, "fp_origin_test.tsv"), sep="\t", index=False)
    pd.set_option("display.width", 250)
    print(t[(t.scenario == "S1") & (t.real_set == "no_degraded")].round(2).to_string(index=False))


if __name__ == "__main__":
    main()
