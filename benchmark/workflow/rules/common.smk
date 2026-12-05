import os
import re
import csv

W = config["workdir"]
REPO = os.path.abspath(config.get("repo_root", ".."))
SCRIPTS = os.path.join(workflow.basedir, "scripts")
RES = os.path.join(workflow.basedir, "resources")
CFG = os.path.abspath("config")
T = int(config.get("threads", 4))
SEED = int(config.get("seed", 11))
SCENARIOS = config.get("scenarios", ["S1"])
MODE = config.get("refdb_mode", "shared")  # shared | production


def env(name):
    """Pre-built env directory (cloud) or the pinned YAML (default, e.g. HPC)."""
    d = config.get("envs_dir")
    return os.path.join(d, name) if d else os.path.join(workflow.basedir, "envs", f"{name}.yaml")


def mem(key, default):
    return int(config.get("mem_mb", {}).get(key, default))


def read_tsv(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


wildcard_constraints:
    sample="[A-Za-z0-9_]+",
    scenario="S1|S2|panel|prod|S[12]_L[0-9]+",
    family="microbench|cami2_gut|cami3_gut|custom",
    karm="kraken2(_conf[0-9]+)?",


# ------------------------------------------------------------------ samples
FAM = config["families"]
MB = FAM.get("microbench", {}) if FAM.get("microbench", {}).get("enabled", True) else {}
CAMI = FAM.get("cami2_gut", {}) if FAM.get("cami2_gut", {}).get("enabled", True) else {}
CAMI3 = FAM.get("cami3_gut", {}) if FAM.get("cami3_gut", {}).get("enabled", True) else {}
CUSTOM = FAM.get("custom", {}) if FAM.get("custom", {}).get("enabled", False) else {}

MONO = {r["sample"]: r for r in read_tsv(os.path.join(CFG, "truth", "monocultures.tsv"))}
MOCKS = {r["sample"]: r for r in read_tsv(os.path.join(CFG, "microbench_mocks.tsv"))}
MIXTAB = os.path.join(CFG, "mixtures.tsv")
MIX = {}
for r in read_tsv(MIXTAB):
    MIX.setdefault(r["mixture"], []).append(r["sample"])
# Length-biased mixtures: monoculture reads cut into pieces of species-specific gamma length
LBTAB = os.path.join(CFG, "lenbias_mixtures.tsv")
for r in read_tsv(LBTAB):
    MIX.setdefault(r["mixture"], []).append(r["sample"])

SAMPLES = {}  # sample -> family
if MB:
    mono_sel = list(MONO) if MB.get("monocultures", "all") == "all" else MB["monocultures"]
    for s in mono_sel:
        SAMPLES[s] = "microbench"
    for s in MB.get("mixtures", []):
        SAMPLES[s] = "microbench"
    for s in MB.get("mocks", []):
        SAMPLES[s] = "microbench"
    for s in MB.get("lenbias_mixtures", []):
        SAMPLES[s] = "microbench"
        # Lower-depth copies (read subsamples of the 1 Gbp mixture): same members, so the same expected species
        for d in MB.get("lenbias_depths_mbp", []):
            SAMPLES[f"{s}_{d}M"] = "microbench"
            MIX[f"{s}_{d}M"] = MIX[s]
if CAMI:
    for i in CAMI["samples"]:
        SAMPLES[f"cami2_gut_{i}"] = "cami2_gut"
if CAMI3:
    for i in CAMI3["samples"]:
        SAMPLES[f"cami3_gut_{i}"] = "cami3_gut"
if CUSTOM:
    for s in CUSTOM["samples"]:
        SAMPLES[s] = "custom"
FAMILIES = sorted(set(SAMPLES.values()))


def samples_of(family):
    return sorted(s for s, f in SAMPLES.items() if f == family)


def fastq(sample):
    fam = SAMPLES[sample]
    override = config.get("fastq_override", {})
    if sample in override:
        return override[sample]
    if fam == "microbench":
        return f"{W}/data/microbench/{sample}.fastq.gz"
    if fam == "cami2_gut":
        return f"{W}/data/cami2/{sample}.fastq.gz"
    if fam == "cami3_gut":
        return f"{W}/data/cami3/{sample}.fastq.gz"
    return CUSTOM["samples"][sample]


def min_len(scenario):
    """Read-length cut-off encoded in the scenario name (S1_L1000 -> 1000), else 0."""
    m = re.fullmatch(r"(S[12])_L([0-9]+)", scenario)
    return int(m.group(2)) if m else 0


def base_scenario(scenario):
    """The database a scenario uses: S1_L1000 -> S1 (length cut-offs reuse the scenario's DB)."""
    return scenario.split("_L")[0]


def reads(wc):
    """Reads a tool run uses: the sample's FASTQ, or a length-filtered copy for S*_L<n> scenarios."""
    n = min_len(wc.scenario)
    return f"{W}/data/lenfilt/L{n}/{wc.sample}.fastq.gz" if n else fastq(wc.sample)


def preset(family):
    return FAM[family].get("preset", "map-ont")


# ------------------------------------------------------------------ tools
TOOLS = config["tools"]
KAPTAIN_FDRS = [str(x) for x in config.get("kaptain_fdrs", [1, 5, 10, 15])]


def arms(tool):
    if tool == "kaptain":
        return [f"kaptain_fdr{f}" for f in KAPTAIN_FDRS]
    return [tool]


ARMS = [a for t in TOOLS for a in arms(t)]


def parsed_targets(family, scenario):
    return [f"{W}/parsed/{family}/{scenario}/{a}/{s}.tsv" for a in ARMS for s in samples_of(family)]


def truth_targets(family):
    return [f"{W}/truth/{family}/{s}.tsv" for s in samples_of(family)]


def db_dir(family, scenario):
    return f"{W}/refdb/{family}/{base_scenario(scenario)}"


# ------------------------------------------------------------------ database paths per scenario
# Shared scenarios (S1, S2, panel) use one genome set per family, indexed for every tool.
# Scenario "prod" uses each tool's own production database (HPC), shared by all families.
PROD = f"{W}/refdb/production"
PRODCFG = config.get("production", {})
SYLPH_PROD = [os.path.basename(u) for u in PRODCFG.get("sylph", {}).get("urls", [])]
_DBF = {  # key: (shared path relative to refdb/<family>/<scenario>, production path relative to PROD)
    "mmi": ("minimap2.mmi", "metapresence/minimap2.mmi"),
    "mp_genomes": ("genomes.tsv", "metapresence/genomes.tsv"),
    "kma": ("kma/kma_db.name", "kaptain/kma_db.name"),
    "lookup": ("kaptain_lookup.tsv", "kaptain/kma_db_lookup.tsv"),
    "kaptain_genomes": ("genomes.tsv", "kaptain/genomes.tsv"),
    "kraken2": ("kraken2/hash.k2d", "kraken2/hash.k2d"),
    "sylph_genomes": ("genomes.tsv", "sylph/genomes.tsv"),
    "metabuli": ("metabuli/db.done", "metabuli/db.done"),
}


def dbf(key):
    def f(wc):
        if wc.scenario == "prod":
            if key == "sylph":
                return [f"{PROD}/sylph/{n}" for n in SYLPH_PROD]
            return f"{PROD}/{_DBF[key][1]}"
        if key == "sylph":
            return f"{db_dir(wc.family, wc.scenario)}/sylph.syldb"
        return f"{db_dir(wc.family, wc.scenario)}/{_DBF[key][0]}"
    return f


def metapresence_ref(wc):
    """Reference argument for metapresence.py: genome directory (shared) or multi-FASTA + bins (prod)."""
    if wc.scenario == "prod":
        return f"{PROD}/metapresence/all.fa -input_bins {PROD}/metapresence/bins.tsv"
    return f"{db_dir(wc.family, wc.scenario)}/genomes"
