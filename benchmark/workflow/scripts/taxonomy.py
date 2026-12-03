"""Minimal NCBI taxdump reader shared by the benchmark scripts."""
import os


class Taxonomy:
    def __init__(self, taxdump_dir, load_names=True):
        self.parent, self.rank = {}, {}
        with open(os.path.join(taxdump_dir, "nodes.dmp")) as fh:
            for line in fh:
                f = line.split("\t|\t", 3)
                self.parent[f[0]] = f[1]
                self.rank[f[0]] = f[2]
        self.merged = {}
        merged = os.path.join(taxdump_dir, "merged.dmp")
        if os.path.exists(merged):
            with open(merged) as fh:
                for line in fh:
                    f = line.rstrip("\t|\n").split("\t|\t")
                    self.merged[f[0]] = f[1]
        self.names = {}
        if load_names:
            with open(os.path.join(taxdump_dir, "names.dmp")) as fh:
                for line in fh:
                    if "scientific name" in line:
                        f = line.split("\t|\t")
                        self.names[f[0]] = f[1]

    def resolve(self, taxid):
        taxid = str(taxid).strip()
        seen = 0
        while taxid in self.merged and seen < 10:
            taxid = self.merged[taxid]
            seen += 1
        return taxid if taxid in self.parent else None

    def lineage(self, taxid):
        """List of taxids from taxid up to the root (inclusive)."""
        taxid = self.resolve(taxid)
        out = []
        while taxid and taxid not in out:
            out.append(taxid)
            p = self.parent.get(taxid)
            if p is None or p == taxid:
                break
            taxid = p
        return out

    def ancestor_at(self, taxid, rank):
        for t in self.lineage(taxid):
            if self.rank.get(t) == rank:
                return t
        return None

    def species(self, taxid):
        return self.ancestor_at(taxid, "species")

    def genus(self, taxid):
        return self.ancestor_at(taxid, "genus")

    def name(self, taxid):
        return self.names.get(str(taxid), "")

    def ranked_lineage(self, taxid, ranks=("superkingdom", "phylum", "class", "order", "family", "genus", "species")):
        lin = {self.rank.get(t): t for t in self.lineage(taxid)}
        # NCBI renamed superkingdom -> domain in 2025 dumps; accept both
        if "superkingdom" not in lin and "domain" in lin:
            lin["superkingdom"] = lin["domain"]
        return [lin.get(r) for r in ranks]
