# Shared reference databases: one genome set per dataset family and scenario,
# built into every tool's own index format.
localrules: download_genomes

SUMMARIES = [f"{W}/ref/ncbi/assembly_summary_{g}.txt" for g in config.get("assembly_summary_groups", ["bacteria", "archaea", "fungi"])]
TAXDUMP = f"{W}/ref/taxdump"
ZYMO_TABLES = [os.path.join(CFG, "truth", f"zymo_{p}.tsv") for p in ("D6322", "D6331", "D6332")]


def truth_inputs(wc):
    if wc.family == "microbench":
        return SUMMARIES + [f"{W}/ref/zymo/{p}.refseq.zip" for p in ("D6322", "D6331", "D6332")] + [f"{TAXDUMP}/nodes.dmp"]
    if wc.family == "cami2_gut":
        return [f"{W}/data/cami2/setup/metadata.tsv", f"{TAXDUMP}/nodes.dmp"]
    if wc.family == "cami3_gut":
        return ([f"{W}/data/cami3/meta/sample_subject_mapping.tsv", f"{TAXDUMP}/nodes.dmp"]
                + [f"{W}/data/cami3/cami3_gut_{i}.reads_mapping.tsv.gz" for i in CAMI3["truth_samples"]])
    raise ValueError(wc.family)


def truth_args(wc):
    if wc.family == "microbench":
        return (f"--zymo-dir {W}/ref/zymo --zymo-tables {' '.join(ZYMO_TABLES)} "
                f"--monocultures {CFG}/truth/monocultures.tsv --assembly-summaries {' '.join(SUMMARIES)}")
    if wc.family == "cami3_gut":
        ts = CAMI3["truth_samples"]
        return (f"--cami3-meta {W}/data/cami3/meta --cami-samples {' '.join(str(x) for x in ts)} "
                f"--cami3-genomes-url {CAMI3['base_url']}/source_genomes.tar.gz --cami3-mappings "
                + " ".join(f"{W}/data/cami3/cami3_gut_{i}.reads_mapping.tsv.gz" for i in ts))
    return f"--cami-setup {W}/data/cami2/setup --cami-samples {' '.join(str(x) for x in CAMI['truth_samples'])}"


rule truth_genomes:
    input:
        truth_inputs,
    output:
        f"{W}/refdb/{{family}}/truth_genomes.tsv",
    params:
        extra=truth_args,
    conda:
        env("eval")
    shell:
        "python3 {SCRIPTS}/prepare_truth_genomes.py --family {wildcards.family} --taxdump {TAXDUMP} "
        "--store {W}/ref/genomes --out {output} {params.extra}"


rule select_genomes:
    input:
        truth=f"{W}/refdb/{{family}}/truth_genomes.tsv",
        summaries=SUMMARIES,
    output:
        f"{W}/refdb/{{family}}/selection.tsv",
    params:
        s=lambda wc: FAM[wc.family].get("selection", {}),
        extra=lambda wc: " ".join(str(x) for x in FAM[wc.family].get("selection", {}).get("extra_species", [])),
    conda:
        env("eval")
    log:
        f"{W}/logs/refdb/{{family}}.selection.log",
    shell:
        "python3 {SCRIPTS}/select_refdb_genomes.py --truth {input.truth} --assembly-summaries {input.summaries} "
        "--taxdump {TAXDUMP} --store {W}/ref/genomes --out {output} "
        "--decoys-per-genus {params.s[decoys_per_genus]} --decoys-per-family {params.s[decoys_per_family]} "
        "--background {params.s[background]} --max-bases {params.s[max_bases]} "
        "--extra-species {params.extra} --seed {SEED} 2> {log}"


rule download_genomes:
    input:
        f"{W}/refdb/{{family}}/selection.tsv",
    output:
        f"{W}/refdb/{{family}}/genomes.done",
    conda:
        env("data")
    shell:
        "python3 {SCRIPTS}/download_genomes.py --selection {input} --jobs 8 --done {output}"


rule build_refdb:
    input:
        sel=lambda wc: f"{W}/refdb/{wc.family}/" + ("truth_genomes.tsv" if wc.scenario == "panel" else "selection.tsv"),
        done=f"{W}/refdb/{{family}}/genomes.done",
    output:
        fa=f"{W}/refdb/{{family}}/{{scenario}}/all.fa.gz",
        genomes=f"{W}/refdb/{{family}}/{{scenario}}/genomes.tsv",
        lookup=f"{W}/refdb/{{family}}/{{scenario}}/kaptain_lookup.tsv",
        acc=f"{W}/refdb/{{family}}/{{scenario}}/acc2taxid.tsv",
        s2t=f"{W}/refdb/{{family}}/{{scenario}}/seqid2taxid.tsv",
        flist=f"{W}/refdb/{{family}}/{{scenario}}/genome_files.txt",
    conda:
        env("eval")
    shell:
        "python3 {SCRIPTS}/build_refdb.py --selection {input.sel} --scenario {wildcards.scenario} "
        "--outdir $(dirname {output.fa})"


rule minimap2_index:
    input:
        f"{W}/refdb/{{family}}/{{scenario}}/all.fa.gz",
    output:
        f"{W}/refdb/{{family}}/{{scenario}}/minimap2.mmi",
    params:
        preset=lambda wc: preset(wc.family),
    threads: T
    resources:
        mem_mb=mem("minimap2_index", 16000),
    benchmark:
        f"{W}/benchmarks/build/{{family}}/{{scenario}}/minimap2.tsv"
    conda:
        env("minimap2")
    shell:
        "minimap2 -x {params.preset} -t {threads} -d {output} {input}"


rule kma_index:
    input:
        f"{W}/refdb/{{family}}/{{scenario}}/all.fa.gz",
    output:
        f"{W}/refdb/{{family}}/{{scenario}}/kma/kma_db.name",
    params:
        opts=config.get("kma_index_opts", ""),
    resources:
        mem_mb=mem("kma_index", 16000),
    benchmark:
        f"{W}/benchmarks/build/{{family}}/{{scenario}}/kma.tsv"
    conda:
        env("kaptain")
    log:
        f"{W}/logs/refdb/{{family}}.{{scenario}}.kma_index.log",
    shell:
        "kma index -i {input} -o $(dirname {output})/kma_db {params.opts} > {log} 2>&1"


rule kraken2_db:
    input:
        fa=f"{W}/refdb/{{family}}/{{scenario}}/all.fa.gz",
        s2t=f"{W}/refdb/{{family}}/{{scenario}}/seqid2taxid.tsv",
        tax=f"{TAXDUMP}/nodes.dmp",
    output:
        f"{W}/refdb/{{family}}/{{scenario}}/kraken2/hash.k2d",
    params:
        db=lambda wc: f"{W}/refdb/{wc.family}/{wc.scenario}/kraken2",
        masking="" if config.get("kraken2_masking", False) else "--no-masking",
        bracken=int(config.get("bracken", True)),
        rlen=config.get("bracken_read_length", 1000),
    threads: T
    resources:
        mem_mb=mem("kraken2_build", 16000),
    benchmark:
        f"{W}/benchmarks/build/{{family}}/{{scenario}}/kraken2.tsv"
    conda:
        env("kraken2")
    log:
        f"{W}/logs/refdb/{{family}}.{{scenario}}.kraken2_build.log",
    shell:
        """
        rm -rf {params.db}; mkdir -p {params.db}/taxonomy
        cp {TAXDUMP}/names.dmp {TAXDUMP}/nodes.dmp {params.db}/taxonomy/
        zcat {input.fa} | awk 'BEGIN{{FS=OFS="\\t"}} NR==FNR{{t[$1]=$2; next}} /^>/{{id=substr($1,2); print ">" id "|kraken:taxid|" t[id]; next}} {{print}}' {input.s2t} - > {params.db}/tagged.fa
        kraken2-build --add-to-library {params.db}/tagged.fa --db {params.db} {params.masking} > {log} 2>&1
        rm {params.db}/tagged.fa
        kraken2-build --build --db {params.db} --threads {threads} >> {log} 2>&1
        if [ {params.bracken} -eq 1 ]; then bracken-build -d {params.db} -t {threads} -k 35 -l {params.rlen} >> {log} 2>&1; fi
        kraken2-build --clean --db {params.db} >> {log} 2>&1
        """


rule sylph_db:
    input:
        f"{W}/refdb/{{family}}/{{scenario}}/genome_files.txt",
    output:
        f"{W}/refdb/{{family}}/{{scenario}}/sylph.syldb",
    threads: T
    resources:
        mem_mb=mem("sylph_build", 8000),
    benchmark:
        f"{W}/benchmarks/build/{{family}}/{{scenario}}/sylph.tsv"
    conda:
        env("sylph")
    log:
        f"{W}/logs/refdb/{{family}}.{{scenario}}.sylph_build.log",
    shell:
        "sylph sketch --gl {input} -o $(dirname {output})/sylph -t {threads} > {log} 2>&1"


rule metabuli_db:
    input:
        flist=f"{W}/refdb/{{family}}/{{scenario}}/genome_files.txt",
        acc=f"{W}/refdb/{{family}}/{{scenario}}/acc2taxid.tsv",
        tax=f"{TAXDUMP}/nodes.dmp",
    output:
        f"{W}/refdb/{{family}}/{{scenario}}/metabuli/db.done",
    params:
        # --max-ram sizes Metabuli's k-mer buffer. When the DB does not fit in one buffer, Metabuli 1.2.0
        # merges the parts with a fixed 16 GiB allocation (segfaults on machines with less RAM).
        ram=config.get("metabuli_build_ram_gb", config.get("metabuli_max_ram_gb", 12)),
    threads: T
    resources:
        mem_mb=mem("metabuli_build", 16000),
    benchmark:
        f"{W}/benchmarks/build/{{family}}/{{scenario}}/metabuli.tsv"
    conda:
        env("metabuli")
    log:
        f"{W}/logs/refdb/{{family}}.{{scenario}}.metabuli_build.log",
    shell:
        """
        d=$(dirname {output}); rm -rf $d; mkdir -p $d
        metabuli build $d {input.flist} {input.acc} --taxonomy-path {TAXDUMP} --threads {threads} --max-ram {params.ram} > {log} 2>&1
        touch {output}
        """
