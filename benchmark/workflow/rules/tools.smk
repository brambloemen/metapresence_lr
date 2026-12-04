# Classifier runs on the shared databases. Every run is benchmarked (wall/CPU time, peak RSS).
RUN = f"{W}/runs/{{family}}/{{scenario}}"
PARSED = f"{W}/parsed/{{family}}/{{scenario}}"
BENCH = f"{W}/benchmarks/{{family}}/{{scenario}}"
DB = f"{W}/refdb/{{family}}/{{scenario}}"

# ---------------------------------------------------------------- minimap2 + Metapresence
rule map_reads:
    input:
        fq=reads,
        mmi=dbf("mmi"),
    output:
        bam=temp(f"{RUN}/minimap2/{{sample}}.bam"),
        bai=temp(f"{RUN}/minimap2/{{sample}}.bam.bai"),
    params:
        preset=lambda wc: preset(wc.family),
        split=lambda wc: f"--split-prefix {W}/tmp/mm2split.{wc.family}.{wc.sample}" if wc.scenario == "prod" else "",
    threads: T
    priority: 10  # consume a temp length-filtered FASTQ before another is made
    resources:
        mem_mb=mem("minimap2", 12000),
    benchmark:
        f"{BENCH}/minimap2/{{sample}}.tsv"
    conda:
        env("minimap2")
    shell:
        """
        minimap2 -ax {params.preset} -t {threads} --secondary=no {params.split} {input.mmi} {input.fq} 2> /dev/null \
          | samtools sort -@ 2 -m 1G -T {output.bam}.tmp -o {output.bam} -
        samtools index {output.bam}
        """


rule metapresence_lr:
    input:
        bam=f"{RUN}/minimap2/{{sample}}.bam",
        bai=f"{RUN}/minimap2/{{sample}}.bam.bai",
        genomes=dbf("mp_genomes"),
    output:
        f"{RUN}/metapresence_lr/{{sample}}_metrics.tsv",
    params:
        prefix=lambda wc, output: output[0].replace("_metrics.tsv", ""),
        ref=metapresence_ref,
    threads: T
    priority: 20  # free the temp BAM before another sample is mapped
    resources:
        mem_mb=mem("metapresence", 12000),
    benchmark:
        f"{BENCH}/metapresence_lr/{{sample}}.tsv"
    conda:
        env("minimap2")
    shell:
        "python3 {REPO}/metapresence.py {params.ref} {input.bam} -p {threads} -o {params.prefix} --long_reads --quiet > /dev/null"


rule metapresence_v1:
    input:
        bam=f"{RUN}/minimap2/{{sample}}.bam",
        bai=f"{RUN}/minimap2/{{sample}}.bam.bai",
        genomes=dbf("mp_genomes"),
    output:
        f"{RUN}/metapresence_v1/{{sample}}_metrics.tsv",
    params:
        prefix=lambda wc, output: output[0].replace("_metrics.tsv", ""),
        ref=metapresence_ref,
    threads: T
    priority: 20  # free the temp BAM before another sample is mapped
    resources:
        mem_mb=mem("metapresence", 12000),
    benchmark:
        f"{BENCH}/metapresence_v1/{{sample}}.tsv"
    conda:
        env("minimap2")
    shell:
        "python3 {RES}/metapresence_v1.0.py {params.ref} {input.bam} -p {threads} -o {params.prefix} --unpaired --quiet > /dev/null"


rule parse_metapresence:
    input:
        metrics=f"{RUN}/{{mp}}/{{sample}}_metrics.tsv",
        genomes=dbf("mp_genomes"),
    output:
        tab=f"{PARSED}/{{mp}}/{{sample}}.tsv",
        genomes=f"{PARSED}/{{mp}}/{{sample}}.genomes.tsv",
    wildcard_constraints:
        mp="metapresence_lr|metapresence_v1",
    conda:
        env("eval")
    shell:
        "python3 {SCRIPTS}/parse_tools.py metapresence --metrics {input.metrics} --genomes {input.genomes} "
        "--sample {wildcards.sample} --tool {wildcards.mp} --out {output.tab}"


# ---------------------------------------------------------------- KAPTAIN (KMA)
rule kaptain:
    input:
        fq=reads,
        db=dbf("kma"),
        lookup=dbf("lookup"),
    output:
        table=f"{RUN}/kaptain/{{sample}}/highest_id.tsv",
        info=[f"{RUN}/kaptain/{{sample}}/query_information_{f}.json" for f in KAPTAIN_FDRS],
    params:
        n=len(KAPTAIN_FDRS),
        fdrs=" ".join(KAPTAIN_FDRS),
        wd=lambda wc: f"{W}/tmp/kaptain/{wc.family}/{wc.scenario}/{wc.sample}",
        subsampling=config.get("kaptain_subsampling", "None"),
    threads: T
    priority: 10
    resources:
        mem_mb=mem("kaptain", 14000),
    benchmark:
        f"{BENCH}/kaptain/{{sample}}.tsv"
    conda:
        env("kaptain")
    log:
        f"{W}/logs/kaptain/{{family}}.{{scenario}}.{{sample}}.log",
    shell:
        """
        rm -rf {params.wd}; mkdir -p {params.wd}
        ln -s {input.fq} {params.wd}/{wildcards.sample}.fastq.gz
        q=$(for i in $(seq {params.n}); do printf "%s " {params.wd}/{wildcards.sample}.fastq.gz; done)
        kaptain --ont-in $q --db $(dirname {input.db})/kma_db --db-lookup {input.lookup} \
          --dir-working {params.wd}/wd --output {params.wd}/out --fdr {params.fdrs} \
          --subsampling {params.subsampling} --threads {threads} > {log} 2>&1
        t=$(find {params.wd}/wd -name kma_tsv_mapstat_extended_wo_pl_collapsed_highest_id.tsv | head -1)
        cp $t {output.table}
        for f in {params.fdrs}; do cp $(dirname $(dirname $t))/query_information_$f.json $(dirname {output.table})/; done
        cp {params.wd}/out/report.html $(dirname {output.table})/report.html || true
        rm -rf {params.wd}
        """


rule parse_kaptain:
    input:
        table=f"{RUN}/kaptain/{{sample}}/highest_id.tsv",
        info=[f"{RUN}/kaptain/{{sample}}/query_information_{f}.json" for f in KAPTAIN_FDRS],
        genomes=dbf("kaptain_genomes"),
    output:
        [f"{PARSED}/kaptain_fdr{f}/{{sample}}.tsv" for f in KAPTAIN_FDRS],
    params:
        out=lambda wc: f"{W}/parsed/{wc.family}/{wc.scenario}/kaptain_fdr{{fdr}}/{wc.sample}.tsv",
        fdrs=" ".join(KAPTAIN_FDRS),
    conda:
        env("eval")
    shell:
        """
        for f in {params.fdrs}; do mkdir -p {W}/parsed/{wildcards.family}/{wildcards.scenario}/kaptain_fdr$f; done
        python3 {SCRIPTS}/parse_tools.py kaptain --kaptain-table {input.table} --info {input.info} --fdrs {params.fdrs} \
          --genomes {input.genomes} --sample {wildcards.sample} --out '{params.out}'
        """


# ---------------------------------------------------------------- Kraken2 (+ Bracken)
def kraken_conf(arm):
    return config.get("kraken2_confidence", {}).get(arm, 0.0)


rule kraken2:
    input:
        fq=reads,
        db=dbf("kraken2"),
    output:
        report=f"{RUN}/{{karm}}/{{sample}}.report",
        bracken=f"{RUN}/{{karm}}/{{sample}}.bracken.tsv",
    params:
        conf=lambda wc: kraken_conf(wc.karm),
        rlen=config.get("bracken_read_length", 1000),
        bracken=int(config.get("bracken", True)),
        mm="--memory-mapping" if config.get("kraken2_memory_mapping", False) else "",
    threads: T
    priority: 10
    resources:
        mem_mb=mem("kraken2", 12000),
    benchmark:
        f"{BENCH}/{{karm}}/{{sample}}.tsv"
    conda:
        env("kraken2")
    log:
        f"{W}/logs/kraken2/{{family}}.{{scenario}}.{{karm}}.{{sample}}.log",
    shell:
        """
        db=$(dirname {input.db})
        kraken2 --db $db --threads {threads} --confidence {params.conf} {params.mm} --report {output.report} --output /dev/null {input.fq} > {log} 2>&1
        if [ {params.bracken} -eq 1 ] && [ -e $db/database{params.rlen}mers.kmer_distrib ]; then
          bracken -d $db -i {output.report} -o {output.bracken} -r {params.rlen} -l S -t 1 >> {log} 2>&1 || touch {output.bracken}
        else
          touch {output.bracken}
        fi
        """


rule parse_kraken2:
    input:
        report=f"{RUN}/{{karm}}/{{sample}}.report",
        bracken=f"{RUN}/{{karm}}/{{sample}}.bracken.tsv",
    output:
        f"{PARSED}/{{karm}}/{{sample}}.tsv",
    params:
        lift=lambda wc: f"--taxdump {TAXDUMP}" if wc.scenario == "prod" else "",
    conda:
        env("eval")
    shell:
        "python3 {SCRIPTS}/parse_tools.py report --report {input.report} --bracken {input.bracken} "
        "--sample {wildcards.sample} --tool {wildcards.karm} {params.lift} --out {output}"


# ---------------------------------------------------------------- sylph
rule sylph:
    input:
        fq=reads,
        db=dbf("sylph"),
    output:
        default=f"{RUN}/sylph/{{sample}}.tsv",
        permissive=f"{RUN}/sylph/{{sample}}.permissive.tsv",
    params:
        m=config.get("sylph_permissive_ani", 85),
    threads: T
    priority: 10
    resources:
        mem_mb=mem("sylph", 8000),
    benchmark:
        f"{BENCH}/sylph/{{sample}}.tsv"
    conda:
        env("sylph")
    log:
        f"{W}/logs/sylph/{{family}}.{{scenario}}.{{sample}}.log",
    shell:
        """
        sylph profile {input.db} -r {input.fq} -t {threads} -o {output.default} > {log} 2>&1
        sylph profile {input.db} -r {input.fq} -t {threads} -m {params.m} -o {output.permissive} >> {log} 2>&1
        """


rule parse_sylph:
    input:
        default=f"{RUN}/sylph/{{sample}}.tsv",
        permissive=f"{RUN}/sylph/{{sample}}.permissive.tsv",
        genomes=dbf("sylph_genomes"),
    output:
        f"{PARSED}/sylph/{{sample}}.tsv",
    conda:
        env("eval")
    shell:
        "python3 {SCRIPTS}/parse_tools.py sylph --profile {input.default} --permissive {input.permissive} "
        "--genomes {input.genomes} --sample {wildcards.sample} --tool sylph --out {output}"


# ---------------------------------------------------------------- Metabuli
rule metabuli:
    input:
        fq=reads,
        db=dbf("metabuli"),
    output:
        f"{RUN}/metabuli/{{sample}}_report.tsv",
    params:
        ram=config.get("metabuli_max_ram_gb", 12),
        extra=config.get("metabuli_extra", ""),
    threads: T
    priority: 10
    resources:
        mem_mb=mem("metabuli", 14000),
    benchmark:
        f"{BENCH}/metabuli/{{sample}}.tsv"
    conda:
        env("metabuli")
    log:
        f"{W}/logs/metabuli/{{family}}.{{scenario}}.{{sample}}.log",
    shell:
        """
        out=$(dirname {output}); mkdir -p $out
        metabuli classify {input.fq} $(dirname {input.db}) $out/{wildcards.sample}_job {wildcards.sample} --seq-mode 3 \
          --threads {threads} --max-ram {params.ram} {params.extra} > {log} 2>&1
        cp $out/{wildcards.sample}_job/{wildcards.sample}_report.tsv {output}
        rm -rf $out/{wildcards.sample}_job
        """


rule parse_metabuli:
    input:
        f"{RUN}/metabuli/{{sample}}_report.tsv",
    output:
        f"{PARSED}/metabuli/{{sample}}.tsv",
    params:
        lift=lambda wc: f"--taxdump {TAXDUMP}" if wc.scenario == "prod" else "",
    conda:
        env("eval")
    shell:
        "python3 {SCRIPTS}/parse_tools.py report --report {input} --sample {wildcards.sample} --tool metabuli {params.lift} --out {output}"
