#!/usr/bin/env python3
"""Species-level evaluation of all tools against the ground truth.

Scoring per sample (species rank, NCBI taxids):
  TP  called & label == positive
  FP  called & species not in truth table (negatives)
  FN  label == positive & not called
  called species labelled 'ambiguous' or 'undetectable' are neither TP nor FP.

Operating points
  default     the tool's own default call (KAPTAIN: FDR-specific template-ID threshold,
              sylph: default profile, Metapresence: default BER/FUG/min_reads rule,
              Kraken2/Metabuli: any species-level read)
  calibrated  one score threshold per tool chosen on the calibration samples (max pooled F1)
              and applied unchanged to the test samples. Metapresence arms additionally get a
              grid over (min_reads, BER, FUG, max_for_fug) on the genome-level metrics.
PR curves pool TP/FP/FN over the samples of a split while sweeping the score threshold.
"""
import argparse
import glob
import itertools
import os
import re

import numpy as np
import pandas as pd

BINS = [(1e-1, 1.01, ">=10%"), (1e-2, 1e-1, "1-10%"), (1e-3, 1e-2, "0.1-1%"), (1e-4, 1e-3, "0.01-0.1%"),
        (1e-5, 1e-4, "0.001-0.01%"), (0, 1e-5, "<0.001%")]


def load_parsed(paths):
    """Returns the parsed calls and every (family, scenario, tool, sample) that was run, including runs that called nothing."""
    dfs, keys = [], []
    for p in paths:
        if p.endswith(".genomes.tsv"):
            continue
        m = re.search(r"parsed/(?P<family>[^/]+)/(?P<scenario>[^/]+)/(?P<tool>[^/]+)/(?P<sample>[^/]+)\.tsv$", p)
        df = pd.read_csv(p, sep="\t", dtype={"species_taxid": str})
        df["family"], df["scenario"], df["tool"], df["sample"] = m["family"], m["scenario"], m["tool"], m["sample"]
        dfs.append(df)
        keys.append(dict(family=m["family"], scenario=m["scenario"], tool=m["tool"], sample=m["sample"]))
    df = pd.concat(dfs, ignore_index=True)
    # Read-count scores depend on sequencing depth, so a threshold calibrated on 0.4 Gbp monocultures would not
    # transfer to 2 Gbp mocks. Count-based scores are therefore turned into per-sample read fractions.
    # Identity/ANI scores (KAPTAIN, sylph) are already depth-independent.
    cnt = df.tool.str.match(r"^(metapresence|kraken2|metabuli)")
    tot = df[cnt].groupby(["family", "scenario", "tool", "sample"]).n_reads.transform("sum")
    df.loc[cnt, "score"] = np.where(tot > 0, df.loc[cnt, "score"] / tot, 0.0)
    return df, pd.DataFrame(keys)


def counts(called, truth):
    pos = set(truth.loc[truth.label == "positive", "species_taxid"])
    excl = set(truth.loc[truth.label.isin(["ambiguous", "undetectable", "contaminant"]), "species_taxid"])
    tp = len(called & pos)
    fp = len(called - pos - excl)
    fn = len(pos - called)
    return tp, fp, fn


def prf(tp, fp, fn):
    p = tp / (tp + fp) if tp + fp else 1.0
    r = tp / (tp + fn) if tp + fn else 0.0
    f = 2 * p * r / (p + r) if p + r else 0.0
    return p, r, f


def pooled_at(df, truths, thr, use_default=False):
    tp = fp = fn = 0
    for s, g in df.groupby("sample"):
        called = set(g.loc[g.called == 1, "species_taxid"]) if use_default else set(g.loc[g.score >= thr, "species_taxid"])
        a, b, c = counts(called, truths[s])
        tp, fp, fn = tp + a, fp + b, fn + c
    # samples in which the tool reported nothing still contribute FN
    for s in set(truths) - set(df["sample"]):
        fn += int((truths[s].label == "positive").sum())
    return tp, fp, fn


def pr_curve(df, truths):
    thrs = np.unique(df.loc[df.score > 0, "score"].values)[::-1]
    if len(thrs) > 400:  # thin out
        thrs = np.unique(np.quantile(thrs, np.linspace(0, 1, 400)))[::-1]
    out = []
    for t in thrs:
        tp, fp, fn = pooled_at(df, truths, t)
        p, r, f = prf(tp, fp, fn)
        out.append((t, p, r, f, tp, fp, fn))
    return pd.DataFrame(out, columns=["threshold", "precision", "recall", "f1", "tp", "fp", "fn"])


def average_precision(curve):
    if curve.empty:
        return 0.0
    c = curve.sort_values("threshold", ascending=False)
    ap, prev_r = 0.0, 0.0
    for _, row in c.iterrows():
        ap += (row.recall - prev_r) * row.precision
        prev_r = max(prev_r, row.recall)
    return ap


def metapresence_grid(gen, truths, grid):
    """Evaluate the multi-parameter Metapresence rule on genome-level metrics."""
    res = []
    for mr, ber, fug, mff in itertools.product(grid["min_reads"], grid["ber"], grid["fug"], grid["max_for_fug"]):
        ok = (gen.read_count >= mr) & np.where(gen.coverage > mff, gen.BER >= ber, (gen.BER >= ber) & (gen.FUG1 >= fug))
        tp = fp = fn = 0
        for s, g in gen[ok].groupby("sample"):
            a, b, c = counts(set(g.species_taxid), truths[s])
            tp, fp, fn = tp + a, fp + b, fn + c
        for s in set(truths) - set(gen[ok]["sample"]):
            fn += int((truths[s].label == "positive").sum())
        p, r, f = prf(tp, fp, fn)
        res.append(dict(min_reads=mr, ber=ber, fug=fug, max_for_fug=mff, precision=p, recall=r, f1=f, tp=tp, fp=fp, fn=fn))
    return pd.DataFrame(res)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--parsed", nargs="+", required=True)
    ap.add_argument("--truth", nargs="+", required=True)
    ap.add_argument("--calibration", nargs="+", required=True, help="family=regex of calibration samples")
    ap.add_argument("--extra-split", nargs="*", default=[],
                    help="family=name=regex: samples matching regex form their own split <name> (held out from "
                         "both calibration and the 'test' split; calibrated thresholds are applied to it)")
    ap.add_argument("--contaminants", nargs="*", default=[],
                    help="per-sample <sample>.contam.tsv files: verified contaminant species are relabelled "
                         "'contaminant' (neither TP nor FP, like 'ambiguous')")
    ap.add_argument("--parsed-root", required=True, help="directory holding parsed/<family>/<scenario>/<tool>/")
    ap.add_argument("--benchmarks", default="")
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)
    calib = dict(x.split("=", 1) for x in args.calibration)
    extra = {}
    for x in args.extra_split:
        fam, name, rx = x.split("=", 2)
        extra.setdefault(fam, []).append((name, re.compile(rx)))
    df, runs = load_parsed(args.parsed)
    truth = pd.concat([pd.read_csv(p, sep="\t", dtype={"species_taxid": str}) for p in args.truth], ignore_index=True)
    for p in args.contaminants:
        c = pd.read_csv(p, sep="\t", dtype={"species_taxid": str})
        c = c[c.verdict.str.startswith("contaminant")] if "verdict" in c else c
        for s, sp in zip(c["sample"], c.species_taxid):
            hit = (truth["sample"] == s) & (truth.species_taxid == sp)
            if hit.any():
                truth.loc[hit & truth.label.isin(["ambiguous", "negative"]), "label"] = "contaminant"
            else:
                truth.loc[len(truth)] = {"sample": s, "species_taxid": sp, "label": "contaminant"}
    truths = {s: g for s, g in truth.groupby("sample")}
    grid = dict(min_reads=[1, 2, 3, 5, 10, 20, 40, 80], ber=[0.5, 0.6, 0.7, 0.8, 0.9], fug=[0.0, 0.2, 0.3, 0.4, 0.5],
                max_for_fug=[0.1, 0.5, 1.0, 2.0, 5.0])

    rows_def, rows_cal, curves, aps, rba, abund, mpgrid = [], [], [], [], [], [], []
    for (fam, scen, tool), kk in runs.groupby(["family", "scenario", "tool"]):
        # an arm that called nothing in a sample (or anywhere) still counts: all its positives are FN
        g = df[(df.family == fam) & (df.scenario == scen) & (df.tool == tool)]
        samples = sorted(set(kk["sample"]))
        rx = re.compile(calib.get(fam, "^$"))
        def split(s):
            if rx.search(s):
                return "calibration"
            return next((n for n, r in extra.get(fam, []) if r.search(s)), "test")
        split_of = {s: split(s) for s in samples}
        extra_s = [(n, [s for s in samples if split_of[s] == n]) for n, _ in extra.get(fam, [])]
        fam_truths = {s: truths[s] for s in samples if s in truths}
        # --- default operating point, per sample
        for s in samples:
            gs = g[g["sample"] == s]
            called = set(gs.loc[gs.called == 1, "species_taxid"])
            tp, fp, fn = counts(called, truths[s])
            p, r, f = prf(tp, fp, fn)
            rows_def.append(dict(family=fam, scenario=scen, tool=tool, sample=s, split=split_of[s], tp=tp, fp=fp, fn=fn,
                                 precision=p, recall=r, f1=f, n_called=len(called)))
        # --- PR curves + calibrated threshold
        cal_s = [s for s in samples if split_of[s] == "calibration"]
        test_s = [s for s in samples if split_of[s] == "test"]
        thr = None
        for split, ss in [("calibration", cal_s), ("test", test_s), ("all", samples)] + extra_s:
            if not ss:
                continue
            c = pr_curve(g[g["sample"].isin(ss)], {s: truths[s] for s in ss})
            c["family"], c["scenario"], c["tool"], c["split"] = fam, scen, tool, split
            curves.append(c)
            aps.append(dict(family=fam, scenario=scen, tool=tool, split=split, aupr=average_precision(c),
                            best_f1=c.f1.max() if len(c) else 0.0,
                            best_f1_threshold=c.loc[c.f1.idxmax(), "threshold"] if len(c) else np.nan))
            if split == "calibration":
                thr = c.loc[c.f1.idxmax(), "threshold"] if len(c) else np.inf  # no scores: calibrated arm calls nothing
        if thr is not None:
            for s in samples:
                gs = g[g["sample"] == s]
                called = set(gs.loc[gs.score >= thr, "species_taxid"])
                tp, fp, fn = counts(called, truths[s])
                p, r, f = prf(tp, fp, fn)
                rows_cal.append(dict(family=fam, scenario=scen, tool=tool, sample=s, split=split_of[s], threshold=thr,
                                     tp=tp, fp=fp, fn=fn, precision=p, recall=r, f1=f, n_called=len(called)))
        # --- recall by abundance bin (default + calibrated), test and calibration splits separately
        for s in samples:
            t = truths[s]
            pos = t[t.label == "positive"]
            gs = g[g["sample"] == s]
            cd = set(gs.loc[gs.called == 1, "species_taxid"])
            cc = set(gs.loc[gs.score >= thr, "species_taxid"]) if thr is not None else set()
            for lo, hi, lab in BINS:
                b = pos[(pos.abund_seq >= lo) & (pos.abund_seq < hi)]
                if len(b):
                    rba.append(dict(family=fam, scenario=scen, tool=tool, sample=s, split=split_of[s], bin=lab, n_pos=len(b),
                                    det_default=int(b.species_taxid.isin(cd).sum()),
                                    det_calibrated=int(b.species_taxid.isin(cc).sum()) if thr is not None else np.nan))  # nan: no calibration samples
        # --- abundance error (default calls), sequence- and genome-based where available
        for s in samples:
            t = truths[s]
            gs = g[g["sample"] == s]
            for kind in ("abund_seq", "abund_genome"):
                if kind not in gs or gs[kind].isna().all() or t[kind].isna().all():
                    continue
                tv = t.set_index("species_taxid")[kind].astype(float)
                tv = tv / tv.sum() if tv.sum() else tv
                pv = gs.loc[gs.called == 1].groupby("species_taxid")[kind].sum().astype(float)
                if pv.sum() <= 0:
                    continue
                pv = pv / pv.sum()
                u = sorted(set(tv.index) | set(pv.index))
                a, b = tv.reindex(u).fillna(0).values, pv.reindex(u).fillna(0).values
                abund.append(dict(family=fam, scenario=scen, tool=tool, sample=s, split=split_of[s], kind=kind,
                                  l1=float(np.abs(a - b).sum()), bray_curtis=float(np.abs(a - b).sum() / (a + b).sum())))
        # --- Metapresence multi-parameter grid
        if tool.startswith("metapresence"):
            gens = []
            for s in samples:
                p = os.path.join(args.parsed_root, fam, scen, tool, f"{s}.genomes.tsv")
                if os.path.exists(p):
                    x = pd.read_csv(p, sep="\t", dtype={"species_taxid": str})
                    x["sample"] = s
                    gens.append(x)
            if gens:
                gen = pd.concat(gens, ignore_index=True)
                gen["FUG1"] = pd.to_numeric(gen["FUG1"], errors="coerce").fillna(0)
                for split, ss in [("calibration", cal_s), ("test", test_s)] + extra_s:
                    if ss:
                        r = metapresence_grid(gen[gen["sample"].isin(ss)], {s: truths[s] for s in ss}, grid)
                        r["family"], r["scenario"], r["tool"], r["split"] = fam, scen, tool, split
                        mpgrid.append(r)

    pd.DataFrame(rows_def).to_csv(f"{args.outdir}/presence_default.tsv", sep="\t", index=False)
    pd.DataFrame(rows_cal).to_csv(f"{args.outdir}/presence_calibrated.tsv", sep="\t", index=False)
    pd.concat(curves).to_csv(f"{args.outdir}/pr_curves.tsv", sep="\t", index=False)
    pd.DataFrame(aps).to_csv(f"{args.outdir}/aupr.tsv", sep="\t", index=False)
    pd.DataFrame(rba).to_csv(f"{args.outdir}/recall_by_abundance.tsv", sep="\t", index=False)
    pd.DataFrame(abund).to_csv(f"{args.outdir}/abundance_error.tsv", sep="\t", index=False)
    if mpgrid:
        mg = pd.concat(mpgrid)
        mg.to_csv(f"{args.outdir}/metapresence_grid.tsv", sep="\t", index=False)
        # calibrated grid point (best F1 on calibration) evaluated on test
        best = []
        for (fam, scen, tool), x in mg.groupby(["family", "scenario", "tool"]):
            cal = x[x.split == "calibration"]
            if cal.empty:
                continue
            b = cal.sort_values(["f1", "precision"], ascending=False).iloc[0]
            key = (x.min_reads == b.min_reads) & (x.ber == b.ber) & (x.fug == b.fug) & (x.max_for_fug == b.max_for_fug)
            for _, r in x[key].iterrows():
                best.append(r.to_dict())
        pd.DataFrame(best).to_csv(f"{args.outdir}/metapresence_grid_calibrated.tsv", sep="\t", index=False)
    # resources
    if args.benchmarks:
        res = []
        for p in glob.glob(os.path.join(args.benchmarks, "**", "*.tsv"), recursive=True):
            rel = os.path.relpath(p, args.benchmarks).rsplit(".tsv", 1)[0].split("/")
            b = pd.read_csv(p, sep="\t")
            res.append(dict(step="/".join(rel[:-1]), item=rel[-1], seconds=b["s"].iloc[0], max_rss_mb=b["max_rss"].iloc[0],
                            cpu_time=b["cpu_time"].iloc[0] if "cpu_time" in b else np.nan))
        pd.DataFrame(res).to_csv(f"{args.outdir}/resources.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
