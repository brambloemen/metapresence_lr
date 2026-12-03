#!/usr/bin/env python3
"""Select the genomes of a shared reference database (one genome per species).

Membership:
  truth       ground-truth genomes (S1 only)
  strainswap  another RefSeq strain of each truth species (S2 only; replaces the truth genome)
  decoy_genus other species of the same genus as a truth species (S1 and S2)
  decoy_family species of other genera of the same family (S1 and S2)
  background  random species from unrelated families (S1 and S2)

Decoys are added round-robin across truth genera/families (first decoy of every
genus, then the second, ...) until the size budget is used, so the database stays
balanced when it is capped.
"""
import argparse
import os
import random
import re
import sys

sys.path.insert(0, os.path.dirname(__file__))
from taxonomy import Taxonomy  # noqa: E402

LEVEL = {"Complete Genome": 0, "Chromosome": 1, "Scaffold": 2, "Contig": 3}


def sanitize(x):
    return re.sub(r"[^A-Za-z0-9_]", "_", x)


def read_tsv(path):
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        return [dict(zip(header, l.rstrip("\n").split("\t"))) for l in fh if l.strip()]


def load_assemblies(paths, tax):
    """species_taxid -> list of assembly dicts (latest, full, not excluded)."""
    by_species = {}
    for p in paths:
        with open(p) as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                f = line.rstrip("\n").split("\t")
                if f[10] != "latest" or f[13] != "Full" or f[20].strip() not in ("", "na"):
                    continue
                if f[19] in ("", "na"):
                    continue
                try:
                    size = int(f[25])
                except (ValueError, IndexError):
                    size = 0
                ftp = f[19].replace("ftp://", "https://").rstrip("/")
                a = dict(acc=f[0], paired=f[17], category=f[4], taxid=f[5], species_taxid=f[6],
                         organism=f[7], strain=f[8], level=LEVEL.get(f[11], 4), date=f[14],
                         url=f"{ftp}/{os.path.basename(ftp)}_genomic.fna.gz", size=size)
                by_species.setdefault(f[6], []).append(a)
    for sp in by_species:
        # reference genome first, then best assembly level, then newest
        by_species[sp].sort(key=lambda a: (a["category"] != "reference genome", a["level"], -int(re.sub(r"\D", "", a["date"]) or 0)))
    return by_species


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--truth", required=True)
    ap.add_argument("--assembly-summaries", nargs="+", required=True)
    ap.add_argument("--taxdump", required=True)
    ap.add_argument("--store", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--decoys-per-genus", type=int, default=5)
    ap.add_argument("--decoys-per-family", type=int, default=3)
    ap.add_argument("--background", type=int, default=150)
    ap.add_argument("--max-bases", type=float, default=2.2e9, help="cap on total bases of S1")
    ap.add_argument("--max-genome-size", type=float, default=15e6, help="skip decoy/background genomes above this size")
    ap.add_argument("--min-level", default="Scaffold", help="worst assembly level allowed for decoys/background")
    ap.add_argument("--extra-species", nargs="*", default=[],
                    help="species taxids always added as decoys (known close confusers, e.g. Shigella for E. coli)")
    ap.add_argument("--seed", type=int, default=11)
    args = ap.parse_args()

    rng = random.Random(args.seed)
    tax = Taxonomy(args.taxdump)
    truth = [r for r in read_tsv(args.truth) if not r["alias_of"]]
    asm = load_assemblies(args.assembly_summaries, tax)
    max_level = LEVEL[args.min_level]

    truth_species = {r["species_taxid"] for r in truth}
    truth_genera = sorted({tax.genus(s) for s in truth_species if tax.genus(s)})
    truth_families = sorted({tax.ancestor_at(s, "family") for s in truth_species if tax.ancestor_at(s, "family")})

    def norm(x):
        return re.sub(r"[^a-z0-9]", "", x.lower()).replace("dsmz", "dsm")

    def named(sp):
        n = tax.name(sp)
        return " sp." not in n and not n.startswith("Candidatus") and "bacterium" not in n

    def best(sp, exclude_accs=(), exclude_strains=()):
        for a in asm.get(sp, []):
            if a["level"] > max_level or (a["size"] and a["size"] > args.max_genome_size):
                continue
            if a["acc"] in exclude_accs or a["paired"] in exclude_accs:
                continue
            st = norm(a["strain"] + " " + a["organism"])
            if any(t and t in st for t in exclude_strains):
                continue
            return a
        return None

    rows = []
    for r in truth:
        size = 0
        rows.append(dict(genome_id=r["genome_id"], species_taxid=r["species_taxid"], species_name=r["species_name"],
                         genus_taxid=tax.genus(r["species_taxid"]) or "", role="truth", url=r["url"],
                         path=r["path"], size=size, in_S1=1, in_S2=0))

    # strain swap: one other assembly per truth species
    truth_accs = set()
    truth_strains = {}
    for r in truth:
        toks = [norm(t) for t in r.get("strain", "").split("/") if len(norm(t)) >= 3 and not t.strip().startswith("Zymo")]
        truth_strains.setdefault(r["species_taxid"], set()).update(toks)
        m = re.search(r"(GC[AF]_\d+\.\d+)", r["source"]) or re.search(r"(GC[AF]_\d+\.\d+)", r["url"])
        if m:
            truth_accs.add(m.group(1))
            truth_accs.add(m.group(1).replace("GCA_", "GCF_"))
            truth_accs.add(m.group(1).replace("GCF_", "GCA_"))
    for sp in sorted(truth_species):
        a = best(sp, exclude_accs=truth_accs, exclude_strains=truth_strains.get(sp, ()))
        if a is None:
            print(f"S2: no alternative strain for species {sp} {tax.name(sp)}", file=sys.stderr)
            continue
        gid = sanitize(a["acc"])
        rows.append(dict(genome_id=gid, species_taxid=sp, species_name=tax.name(sp), genus_taxid=tax.genus(sp) or "",
                         role="strainswap", url=a["url"], path=os.path.join(args.store, f"{gid}.fna.gz"),
                         size=a["size"], in_S1=0, in_S2=1))

    used_species = set(truth_species)
    # candidate decoys per genus / family
    species_by_genus, species_by_family = {}, {}
    for sp in asm:
        g = tax.genus(sp)
        if g in truth_genera:
            species_by_genus.setdefault(g, []).append(sp)
        fam = tax.ancestor_at(sp, "family")
        if fam in truth_families and g not in truth_genera:
            species_by_family.setdefault(fam, []).append(sp)
    queues = [("decoy_extra", [s for s in args.extra_species if s not in used_species])]
    for g in truth_genera:
        c = [s for s in sorted(species_by_genus.get(g, [])) if s not in used_species and named(s)]
        rng.shuffle(c)
        c.sort(key=lambda s: asm[s][0]["category"] != "reference genome")
        queues.append(("decoy_genus", c[: args.decoys_per_genus]))
    for f in truth_families:
        c = [s for s in sorted(species_by_family.get(f, [])) if s not in used_species and named(s)]
        rng.shuffle(c)
        c.sort(key=lambda s: asm[s][0]["category"] != "reference genome")
        queues.append(("decoy_family", c[: args.decoys_per_family]))

    truth_bases = sum(os.path.getsize(r["path"]) * 3.2 if os.path.exists(r["path"]) else 3e6 for r in truth)
    total = truth_bases  # rough estimate (gzip ratio ~3.2)
    budget_decoys = args.max_bases * 0.8
    added = True
    depth = 0
    while added:
        added = False
        for role, q in queues:
            if depth < len(q):
                sp = q[depth]
                if sp in used_species:
                    continue
                a = best(sp)
                if a is None:
                    continue
                if total + (a["size"] or 4e6) > budget_decoys:
                    continue
                used_species.add(sp)
                total += a["size"] or 4e6
                gid = sanitize(a["acc"])
                rows.append(dict(genome_id=gid, species_taxid=sp, species_name=tax.name(sp), genus_taxid=tax.genus(sp) or "",
                                 role=role, url=a["url"], path=os.path.join(args.store, f"{gid}.fna.gz"),
                                 size=a["size"], in_S1=1, in_S2=1))
                added = True
        depth += 1

    # background: random species from unrelated families (prokaryotes only)
    bg_pool = [sp for sp in sorted(asm) if sp not in used_species and named(sp)
               and tax.ancestor_at(sp, "family") not in truth_families
               and asm[sp][0]["category"] == "reference genome"]
    rng.shuffle(bg_pool)
    nbg = 0
    for sp in bg_pool:
        if nbg >= args.background:
            break
        a = best(sp)
        if a is None or total + (a["size"] or 4e6) > args.max_bases:
            continue
        lin = tax.ranked_lineage(sp)
        if lin[0] not in ("2", "2157"):  # Bacteria, Archaea
            continue
        used_species.add(sp)
        total += a["size"] or 4e6
        nbg += 1
        gid = sanitize(a["acc"])
        rows.append(dict(genome_id=gid, species_taxid=sp, species_name=tax.name(sp), genus_taxid=tax.genus(sp) or "",
                         role="background", url=a["url"], path=os.path.join(args.store, f"{gid}.fna.gz"),
                         size=a["size"], in_S1=1, in_S2=1))

    cols = ["genome_id", "species_taxid", "species_name", "genus_taxid", "role", "url", "path", "size", "in_S1", "in_S2"]
    with open(args.out, "w") as out:
        out.write("\t".join(cols) + "\n")
        for r in rows:
            out.write("\t".join(str(r[c]) for c in cols) + "\n")
    from collections import Counter
    print("selected:", dict(Counter(r["role"] for r in rows)), f"~{total/1e9:.2f} Gbp", file=sys.stderr)


if __name__ == "__main__":
    main()
