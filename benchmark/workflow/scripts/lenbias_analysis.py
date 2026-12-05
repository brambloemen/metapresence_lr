#!/usr/bin/env python3
"""Length-biased mixtures: does taxon-dependent read length change detection near the limit?

For every lbmix sample (1 Gbp parents and their <d>M read subsamples) and every expected species:
whether each tool called it, its truth reads/bases, and the realised read length of that species
(from the parent's composition table). Writes:
  lenbias_depth_detection.tsv  long table (tool x depth x composition x condition x species)
  lenbias_depth_summary.tsv    per tool x depth x condition: detected/expected, FP, F1
  lenbias_depth_flips.tsv      per tool x depth: paired species flips biasX vs ctrl (same composition, same bases)
"""
import argparse
import glob
import os
import re

import pandas as pd


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workdir", required=True)
    ap.add_argument("--scenario", default="S1")
    ap.add_argument("--out-dir", required=True)
    a = ap.parse_args()
    W = a.workdir
    rx = re.compile(r"^lbmix_([A-Za-z0-9]+)_([A-Za-z0-9]+)(?:_([0-9]+)M)?$")

    p = pd.concat([pd.read_csv(f, sep="\t", dtype={"species_taxid": str, "tool": str})
                   for f in glob.glob(f"{W}/parsed/microbench/{a.scenario}/*/lbmix_*.tsv")]).dropna(subset=["tool"])
    t = pd.concat([pd.read_csv(f, sep="\t", dtype={"species_taxid": str})
                   for f in glob.glob(f"{W}/truth/microbench/lbmix_*.tsv") if not f.endswith(".summary.tsv")])
    mono = {}
    for f in glob.glob(f"{W}/truth/microbench/mono_*.tsv"):
        if f.endswith(".summary.tsv"):
            continue
        d = pd.read_csv(f, sep="\t", dtype={"species_taxid": str})
        d = d[d.expected == 1]
        if len(d):
            mono[os.path.basename(f)[:-4]] = d.species_taxid.iloc[0]
    comp = []
    for f in glob.glob(f"{W}/data/microbench/lbmix_*.composition.tsv"):
        c = pd.read_csv(f, sep="\t")
        c["parent"] = os.path.basename(f).split(".")[0]
        comp.append(c)
    comp = pd.concat(comp)
    comp["species_taxid"] = comp["sample"].map(mono)

    def meta(s):
        m = rx.match(s)
        return m.group(1), m.group(2), int(m.group(3) or 1000), f"lbmix_{m.group(1)}_{m.group(2)}"

    t[["composition", "condition", "depth_mbp", "parent"]] = pd.DataFrame([meta(s) for s in t["sample"]], index=t.index)
    exp = t[t.expected == 1].merge(comp[["parent", "species_taxid", "fraction", "target_mean_bp", "median_bp"]],
                                   on=["parent", "species_taxid"])
    called = p[p.called == 1]
    cset = set(zip(called["sample"], called.tool, called.species_taxid))
    rows = []
    for tool in sorted(p.tool.unique()):
        e = exp.copy()
        e["tool"] = tool
        e["called"] = [int((s, tool, sp) in cset) for s, sp in zip(e["sample"], e.species_taxid)]
        rows.append(e)
    det = pd.concat(rows)[["tool", "depth_mbp", "composition", "condition", "sample", "species_taxid", "species_name",
                           "fraction", "target_mean_bp", "median_bp", "reads", "bases", "label", "called"]]
    det.to_csv(os.path.join(a.out_dir, "lenbias_depth_detection.tsv"), sep="\t", index=False)

    # FP: called species that are neither expected nor ambiguous/undetectable/contaminant-relabelled
    lab = t.set_index(["sample", "species_taxid"]).label
    c2 = called.copy()
    c2["label"] = [lab.get((s, sp), "negative") for s, sp in zip(c2["sample"], c2.species_taxid)]
    c2[["composition", "condition", "depth_mbp", "parent"]] = pd.DataFrame([meta(s) for s in c2["sample"]], index=c2.index)
    fp = c2[c2.label == "negative"].groupby(["tool", "depth_mbp", "condition"]).size().rename("fp")
    pos = det[det.label == "positive"]
    s = pos.groupby(["tool", "depth_mbp", "condition"]).agg(tp=("called", "sum"), positives=("called", "size"))
    s = s.join(fp).fillna({"fp": 0})
    s["fn"] = s.positives - s.tp
    s["f1"] = 2 * s.tp / (2 * s.tp + s.fp + s.fn)
    s.reset_index().to_csv(os.path.join(a.out_dir, "lenbias_depth_summary.tsv"), sep="\t", index=False)

    # paired flips against ctrl (expected species, any label)
    k = ["tool", "depth_mbp", "composition", "species_taxid"]
    ctrl = det[det.condition == "ctrl"].set_index(k)[["called", "reads"]]
    fl = []
    for cond in sorted(set(det.condition) - {"ctrl"}):
        b = det[det.condition == cond].set_index(k)[["called", "reads", "species_name", "fraction", "median_bp"]]
        j = b.join(ctrl, rsuffix="_ctrl")
        j["condition"] = cond
        fl.append(j.reset_index())
    fl = pd.concat(fl)
    fl["read_ratio"] = (fl.reads / fl.reads_ctrl).round(2)
    fl["flip"] = (fl.called - fl.called_ctrl).map({1: "gained", -1: "lost", 0: ""})
    fl[fl.flip != ""].to_csv(os.path.join(a.out_dir, "lenbias_depth_flips.tsv"), sep="\t", index=False)
    print(s.round(3).to_string())
    print(fl[fl.flip != ""][["tool", "depth_mbp", "composition", "condition", "species_name", "fraction",
                             "reads_ctrl", "reads", "read_ratio", "flip"]].to_string(index=False))


if __name__ == "__main__":
    main()
