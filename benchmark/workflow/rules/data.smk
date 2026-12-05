# Downloads run as local rules (HPC: on the head node, which usually has internet).
localrules: taxdump, assembly_summary, zymo_zip, fetch_mono, fetch_mock, fetch_cami_setup, fetch_cami_sample, fetch_cami3_meta, fetch_cami3_sample


rule taxdump:
    output:
        expand(f"{W}/ref/taxdump/{{f}}.dmp", f=["names", "nodes", "merged", "delnodes"]),
    params:
        url=config["taxdump_url"],
    conda:
        env("data")
    shell:
        """
        d=$(dirname {output[0]}); mkdir -p $d
        curl -sS --fail --retry 5 -o $d/taxdump.zip {params.url}
        python3 -c "import zipfile,sys; zipfile.ZipFile(sys.argv[1]).extractall(sys.argv[2], members=['names.dmp','nodes.dmp','merged.dmp','delnodes.dmp'])" $d/taxdump.zip $d
        rm $d/taxdump.zip
        """


rule assembly_summary:
    output:
        f"{W}/ref/ncbi/assembly_summary_{{group}}.txt",
    conda:
        env("data")
    shell:
        "curl -sS --fail --retry 5 -o {output} https://ftp.ncbi.nlm.nih.gov/genomes/refseq/{wildcards.group}/assembly_summary.txt"


rule zymo_zip:
    output:
        f"{W}/ref/zymo/{{product}}.refseq.zip",
    conda:
        env("data")
    shell:
        "curl -sS --fail --retry 5 -o {output} https://s3.amazonaws.com/zymo-files/BioPool/{wildcards.product}.refseq.zip"


rule fetch_mono:
    output:
        f"{W}/data/microbench/{{sample}}.fastq.gz",
    wildcard_constraints:
        sample="mono_[a-z]+",
    params:
        acc=lambda wc: MONO[wc.sample]["run_acc"],
        total=lambda wc: MONO[wc.sample]["total_bases"],
        target=MB.get("mono_bases", "all"),
        tmp=f"{W}/tmp/sra",
    threads: 2
    conda:
        env("data")
    log:
        f"{W}/logs/fetch/{{sample}}.log",
    shell:
        "bash {SCRIPTS}/fetch_sra.sh {params.acc} {params.total} {params.target} {SEED} {output} {params.tmp}/{wildcards.sample} {threads} > {log} 2>&1"


rule fetch_mock:
    output:
        f"{W}/data/microbench/{{sample}}.fastq.gz",
    wildcard_constraints:
        sample="zymo_[a-z]+",
    params:
        acc=lambda wc: MOCKS[wc.sample]["run_acc"],
        total=lambda wc: MOCKS[wc.sample]["total_bases"],
        target=MB.get("mock_bases", "all"),
        tmp=f"{W}/tmp/sra",
        mode=config.get("sra_mode", {}).get("mocks", "download"),
    threads: 4
    conda:
        env("data")
    log:
        f"{W}/logs/fetch/{{sample}}.log",
    shell:
        "bash {SCRIPTS}/fetch_sra.sh {params.acc} {params.total} {params.target} {SEED} {output} {params.tmp}/{wildcards.sample} {threads} {params.mode} > {log} 2>&1"


rule make_mixture:
    input:
        lambda wc: [f"{W}/data/microbench/{s}.fastq.gz" for s in MIX[wc.sample]],
    output:
        fq=f"{W}/data/microbench/{{sample}}.fastq.gz",
        comp=f"{W}/data/microbench/{{sample}}.composition.tsv",
    wildcard_constraints:
        sample="mix_[0-9]+",
    params:
        pairs=lambda wc: " ".join(f"{s}={W}/data/microbench/{s}.fastq.gz" for s in MIX[wc.sample]),
        bases=MB.get("mixture_bases", 1e9),
    conda:
        env("eval")
    shell:
        "python3 {SCRIPTS}/make_mixture.py --mixture {wildcards.sample} --table {MIXTAB} --fastq {params.pairs} "
        "--target-bases {params.bases} --seed {SEED} --out {output.fq} --composition {output.comp}"


rule make_lenbias_mixture:
    input:
        lambda wc: [f"{W}/data/microbench/{s}.fastq.gz" for s in MIX[wc.sample]],
    output:
        fq=f"{W}/data/microbench/{{sample}}.fastq.gz",
        comp=f"{W}/data/microbench/{{sample}}.composition.tsv",
    wildcard_constraints:
        sample="lbmix_[A-Za-z0-9]+_[A-Za-z0-9]+",
    params:
        pairs=lambda wc: " ".join(f"{s}={W}/data/microbench/{s}.fastq.gz" for s in MIX[wc.sample]),
        bases=MB.get("mixture_bases", 1e9),
    conda:
        env("eval")
    shell:
        "python3 {SCRIPTS}/make_mixture.py --mixture {wildcards.sample} --table {LBTAB} --fastq {params.pairs} "
        "--target-bases {params.bases} --seed {SEED} --out {output.fq} --composition {output.comp}"


rule subsample_lenbias:
    """Lower-depth length-biased mixture: Bernoulli read subsample of the 1 Gbp mixture, so fragments and
    length distributions are identical across depths and depth is the only variable."""
    input:
        f"{W}/data/microbench/{{parent}}.fastq.gz",
    output:
        f"{W}/data/microbench/{{parent}}_{{d}}M.fastq.gz",
    wildcard_constraints:
        parent="lbmix_[A-Za-z0-9]+_[A-Za-z0-9]+",
        d="[0-9]+",
    params:
        bases=lambda wc: int(wc.d) * 1_000_000,
    conda:
        env("eval")
    shell:
        "python3 {SCRIPTS}/subsample_fastq.py --fastq {input} --target-bases {params.bases} --seed {SEED} --out {output}"


rule length_filter:
    """Minimum read-length cut-off, applied after subsampling as a user's pipeline would."""
    input:
        lambda wc: fastq(wc.sample),
    output:
        temp(f"{W}/data/lenfilt/L{{n}}/{{sample}}.fastq.gz"),
    wildcard_constraints:
        n="[0-9]+",
    conda:
        env("eval")
    shell:
        "python3 {SCRIPTS}/length_filter.py --min-len {wildcards.n} --fastq {input} --out {output}"


rule fetch_cami_setup:
    output:
        meta=f"{W}/data/cami2/setup/metadata.tsv",
    params:
        url=CAMI.get("base_url", "") + "/setup.tar.gz",
    conda:
        env("data")
    shell:
        """
        d=$(dirname {output.meta}); mkdir -p $d
        curl -sS --fail --retry 5 {params.url} | tar -xzf - -C $d --exclude 'anonymous_gsa_pooled.fasta.gz' --exclude 'gsa_pooled_mapping.tsv.gz'
        """


rule fetch_cami_sample:
    output:
        fq=f"{W}/data/cami2/cami2_gut_{{i}}.fastq.gz",
        mapping=f"{W}/data/cami2/cami2_gut_{{i}}.reads_mapping.tsv.gz",
    params:
        url=lambda wc: f"{CAMI['base_url']}/sample_{wc.i}.tar.gz",
        target=CAMI.get("sample_bases", "all"),
        expected=CAMI.get("expected_bases", 5.0e9),
    conda:
        env("data")
    log:
        f"{W}/logs/fetch/cami2_gut_{{i}}.log",
    shell:
        "python3 {SCRIPTS}/fetch_cami2.py --url {params.url} --target-bases {params.target} --expected-bases {params.expected} "
        "--seed {SEED} --out-reads {output.fq} --out-mapping {output.mapping} > {log} 2>&1"


# CAMI III toy human gut, long reads (simulated ONT R10). Same per-sample tarball layout as CAMI II
# (anonymous_reads.fq.gz + reads_mapping.tsv.gz), so fetch_cami2.py is reused.
rule fetch_cami3_meta:
    output:
        cov=directory(f"{W}/data/cami3/meta/coverages"),
        prof=directory(f"{W}/data/cami3/meta/taxonomic_profiles"),
        subj=f"{W}/data/cami3/meta/sample_subject_mapping.tsv",
    params:
        url=CAMI3.get("base_url", ""),
    conda:
        env("data")
    shell:
        """
        d=$(dirname {output.subj}); mkdir -p $d
        curl -sS --fail --retry 5 {params.url}/coverages.tar.gz | tar -xzf - -C $d
        curl -sS --fail --retry 5 {params.url}/taxonomic_profiles.tar.gz | tar -xzf - -C $d
        curl -sS --fail --retry 5 -o {output.subj} $(dirname {params.url})/sample_subject_mapping.tsv
        """


rule fetch_cami3_sample:
    output:
        fq=f"{W}/data/cami3/cami3_gut_{{i}}.fastq.gz",
        mapping=f"{W}/data/cami3/cami3_gut_{{i}}.reads_mapping.tsv.gz",
    params:
        url=lambda wc: f"{CAMI3['base_url']}/sample_{wc.i}_reads.tar.gz",
        target=CAMI3.get("sample_bases", "all"),
        expected=CAMI3.get("expected_bases", 5.0e9),
    conda:
        env("data")
    log:
        f"{W}/logs/fetch/cami3_gut_{{i}}.log",
    shell:
        "python3 {SCRIPTS}/fetch_cami2.py --url {params.url} --target-bases {params.target} --expected-bases {params.expected} "
        "--seed {SEED} --out-reads {output.fq} --out-mapping {output.mapping} > {log} 2>&1"
