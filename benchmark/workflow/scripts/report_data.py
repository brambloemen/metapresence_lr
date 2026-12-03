#!/usr/bin/env python3
"""Bundle the evaluation tables into one compact JSON for the interactive results page.

Includes pooled presence metrics per (family, scenario, tool, split, operating point), thinned PR curves,
recall by abundance bin, abundance errors, resources, and the genome-level Metapresence metrics
(coverage, BER, FUG1, reads) labelled TP / FP / ambiguous against the truth, for the BER/FUG scatter.
"""
import argparse
import glob
import json
import os

import numpy as np
import pandas as pd


def pooled(df, keys):
    g = df.groupby(keys)[["tp", "fp", "fn"]].sum().reset_index()
    g["precision"] = np.where(g.tp + g.fp > 0, g.tp / (g.tp + g.fp).replace(0, 1), 1.0)
    g["recall"] = np.where(g.tp + g.fn > 0, g.tp / (g.tp + g.fn).replace(0, 1), 0.0)
    g["f1"] = np.where(g.precision + g.recall > 0, 2 * g.precision * g.recall / (g.precision + g.recall), 0.0)
    return g


def r(df, nd=4):
    return json.loads(df.round(nd).to_json(orient="records"))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--eval", required=True, help="eval/ directory")
    ap.add_argument("--workdir", required=True, help="benchmark workdir (parsed/, truth/)")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    E = lambda f: pd.read_csv(os.path.join(a.eval, f), sep="\t")
    out = {}
    d = E("presence_default.tsv")
    c = E("presence_calibrated.tsv")
    d["op"], c["op"] = "default", "calibrated"
    per_sample = pd.concat([d, c], ignore_index=True)
    out["per_sample"] = r(per_sample[["family", "scenario", "tool", "sample", "split", "op", "tp", "fp", "fn", "n_called"]])
    out["pooled"] = r(pooled(per_sample, ["family", "scenario", "tool", "split", "op"]))
    thr = c.groupby(["family", "scenario", "tool"]).threshold.first().reset_index()
    out["thresholds"] = r(thr, 6)
    out["aupr"] = r(E("aupr.tsv"))
    pr = E("pr_curves.tsv")
    thin = []
    for _, g in pr.groupby(["family", "scenario", "tool", "split"]):
        g = g.sort_values("recall")
        if len(g) > 80:
            g = g.iloc[np.unique(np.linspace(0, len(g) - 1, 80).astype(int))]
        thin.append(g)
    out["pr"] = r(pd.concat(thin)[["family", "scenario", "tool", "split", "threshold", "precision", "recall"]], 5)
    rba = E("recall_by_abundance.tsv")
    out["recall_bins"] = r(rba.groupby(["family", "scenario", "tool", "split", "bin"])[["n_pos", "det_default", "det_calibrated"]]
                           .sum().reset_index())
    ab = E("abundance_error.tsv")
    out["abundance"] = r(ab.groupby(["family", "scenario", "tool", "split", "kind"])[["l1", "bray_curtis"]].mean().reset_index())
    for f in ("metapresence_grid_calibrated.tsv",):
        if os.path.exists(os.path.join(a.eval, f)):
            out["mp_grid_best"] = r(E(f))
    res = E("resources.tsv")
    res["tool"] = res.step.str.split("/").str[-1]
    out["resources"] = r(res.groupby(["step", "tool"]).agg(seconds=("seconds", "sum"), max_rss_mb=("max_rss_mb", "max"),
                                                          n=("item", "count")).reset_index(), 1)
    # genome-level Metapresence metrics with labels
    truth = pd.concat([pd.read_csv(p, sep="\t", dtype={"species_taxid": str})
                       for p in glob.glob(os.path.join(a.workdir, "truth", "*", "*.tsv")) if not p.endswith("summary.tsv")])
    lab = {(s, t): l for s, t, l in zip(truth["sample"], truth.species_taxid, truth.label)}
    gens = []
    for p in glob.glob(os.path.join(a.workdir, "parsed", "*", "*", "metapresence_*", "*.genomes.tsv")):
        fam, scen, tool = p.split("/")[-4:-1]
        s = os.path.basename(p)[: -len(".genomes.tsv")]
        g = pd.read_csv(p, sep="\t", dtype={"species_taxid": str})
        g = g[g.read_count >= 1]
        g["label"] = [{"positive": "TP", "ambiguous": "ambiguous", "undetectable": "TP"}.get(lab.get((s, t)), "FP")
                      for t in g.species_taxid]
        g["family"], g["scenario"], g["tool"], g["sample"] = fam, scen, tool, s
        gens.append(g)
    if gens:
        gg = pd.concat(gens, ignore_index=True)
        gg["FUG1"] = pd.to_numeric(gg.FUG1, errors="coerce")
        out["mp_genomes"] = r(gg[["family", "scenario", "tool", "sample", "species_taxid", "coverage", "BER", "FUG1",
                                 "read_count", "called", "label"]], 4)
    with open(a.out, "w") as fh:
        json.dump(out, fh, separators=(",", ":"))
    print({k: len(v) for k, v in out.items()})


if __name__ == "__main__":
    main()
